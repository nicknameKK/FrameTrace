"""Phase 2 CLI integration using generated small BAMs only."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from contextlib import redirect_stderr
import pysam

from frametrace.cli import (main, CANDIDATE_FIELDS, normalize_candidate_fields,
                            tsv, check_alignment)
from frametrace.triage import (
    ASSEMBLY_POLISHING_ERROR as ERROR, INSUFFICIENT_EVIDENCE_UNRESOLVED as NONE,
    PLATFORM_DISCORDANT_UNRESOLVED as CONFLICT, HETEROZYGOUS_LOF as HET, CONFIRMED_TRUE_LOF as LOF,
)
from test_phase2_evidence import DEFAULTS, WGS, RNA, LEFT, RIGHT, SITE, candidate, votes, record, fixture_bam


def generate(c, platform, kind):
    def make(n, restored, prefix):
        return votes(c, n, restored, prefix)
    if kind=="empty":
        return []
    if kind=="het":
        reads=make(20,True,"a")+make(20,False,"b")
    elif kind=="weak":
        reads=make(14,True,"a")
        reads.extend(record(f"other{i}", LEFT+"C"+c.ref+RIGHT,
                     [(0,SITE),(1,1),(0,len(c.ref)+len(RIGHT))], bool(i%2)) for i in range(6))
    elif kind=="veto":
        reads=make(36,True,"a")+make(4,False,"b")
    elif kind=="noisy":
        reads=make(28,True,"a")
        for r in reads[20:]:
            r.query_qualities[SITE]=0
    else:
        reads=make(40,kind!="lof","a")
    if platform not in (WGS,RNA):
        return reads
    result=[]
    for i,r in enumerate(reads):
        for mate in (1,2):
            tags=({"NH":1,"RG":"lane1" if i<20 else "lane3"} if platform==RNA
                  else {"AS":100,"XS":10} if kind!="stripped" else {"AS":100})
            # Same QNAME in two independent RNA libraries.
            name=f"r{i%20}" if platform==RNA else r.query_name
            result.append(record(name,r.query_sequence,r.cigartuples,r.is_reverse != (mate==2),
                                 tags,mate,255 if platform==RNA else 60))
    return result


def inputs(root,key,hp,kinds,ablation=False):
    d=root/key
    d.mkdir()
    c=candidate("C"*hp,"C"*(hp-1),key)
    tsv(d/"candidates.tsv",CANDIDATE_FIELDS,[normalize_candidate_fields(c)])
    args=["audit","--fasta",str(d/"ref.fa"),"--candidates",str(d/"candidates.tsv"),"--out-dir",str(d/"audit")]
    for p,kind in kinds.items():
        _,bam=fixture_bam(d, LEFT+c.ref+RIGHT, generate(c,p,kind),p)
        args.extend(["--bam",p+"="+str(bam)])
    if ablation:
        config=d/"veto_only.toml"
        config.write_text(DEFAULTS.read_text().replace('"require_agreement"','"conflict_veto_only"'))
        args.extend(["--config",str(config)])
    return d,args


def verify_bad_inputs(root):
    rejected=[]
    def reject(key,args,expected):
        log=root/(key+".log")
        try:
            with log.open("x") as f,redirect_stderr(f):
                main(args)
        except SystemExit as e:
            if e.code!=2 or expected not in log.read_text():raise AssertionError(log.read_text()) from e
            rejected.append({"case":key,"check":expected,"passed":1})
            return
        raise AssertionError(key+" unexpectedly accepted")
    d,args=inputs(root,"missing_tags",5,{"hifi":"restore",WGS:"stripped"})
    reject("no_wgs_tags",args,"competing alignment")
    reject("duplicate_platform",args+["--bam","hifi="+str(d/"hifi.bam")],"unique PLATFORM")
    reject("same_bam",args+["--bam",RNA+"="+str(d/"hifi.bam")],"reuse the same BAM")
    for key,pg in [
        ("stripped_tags",{"ID":"samtools","CL":"samtools view -x XS,XA input.bam"}),
        ("stripped_secondary",{"ID":"samtools","CL":"samtools view -F 0x100 input.bam"}),
        ("disabled_xa",{"ID":"bwa","CL":"bwa mem -h 0 ref r1 r2"}),
        ("disabled_minimap",{"ID":"minimap2","CL":"minimap2 -N0 -ax sr"}),
        ("bad_reference",None),("bad_md5",None),("bad_sort",None)]:
        wgs=d/(key+".bam")
        with pysam.AlignmentFile(str(d/(WGS+".bam")),"rb") as bam:
            header=bam.header.to_dict()
        if pg:header["PG"]=[pg]
        elif key=="bad_reference":header["SQ"][0]["LN"]+=1
        elif key=="bad_sort":header["HD"]["SO"]="queryname"
        else:header["SQ"][0]["M5"]="0"*32
        with pysam.AlignmentFile(str(wgs),"wb",header=header):pass
        pysam.index(str(wgs))
        expected=("retain competing" if pg else "coordinate-sorted" if key=="bad_sort" else "disagrees")
        reject(key,[x if not x.startswith(WGS+"=") else WGS+"="+str(wgs) for x in args],expected)
    path=d/"not_indexed.bam"
    path.write_bytes((d/(WGS+".bam")).read_bytes())
    reject("missing_bai",[x if not x.startswith(WGS+"=") else WGS+"="+str(path) for x in args],"no BAI or CSI")
    tsv(root/"invalid_inputs.tsv",tuple(rejected[0]),rejected)


def run(out):
    out.mkdir()
    cases=[(f"wgs_hp{hp}",hp,{"hifi":"restore",WGS:"restore"},ERROR,False) for hp in range(1,10)]
    cases.extend([
        ("wgs_conflict",8,{"hifi":"restore",WGS:"lof"},CONFLICT,False),
        ("wgs_true",5,{"hifi":"lof",WGS:"lof"},LOF,False),
        ("wgs_het",4,{"hifi":"het",WGS:"het"},HET,False),
        ("rna_restore",8,{"hifi":"restore",RNA:"restore"},ERROR,False),
        ("rna_nmd",8,{"hifi":"lof",RNA:"empty"},LOF,False),
        ("rna_ase",7,{"hifi":"het",RNA:"restore"},HET,False),
        ("rna_missing",7,{"hifi":"restore",RNA:"empty"},NONE,False),
        ("rna_only",7,{RNA:"restore"},NONE,False),
        ("ont_noisy",2,{"hifi":"restore","ont":"noisy"},ERROR,False),
        ("ont_strict",7,{"hifi":"restore","ont":"weak"},NONE,False),
        ("ont_veto_only",7,{"hifi":"restore","ont":"weak"},ERROR,True),
        ("ont_veto_short",4,{"hifi":"restore","ont":"weak"},NONE,True),
        ("ont_allele_conflict",7,{"hifi":"restore","ont":"het"},CONFLICT,True),
        ("ont_bilateral",7,{"hifi":"restore","ont":"veto"},NONE,True),
        ("ont_only",8,{"ont":"restore"},NONE,False),
    ])
    results=[]
    for key,hp,kinds,expected,policy in cases:
        d,args=inputs(out,key,hp,kinds,policy)
        assert main(args)==0
        r,=json.loads((d/"audit/audit.json").read_text())
        assert r["id"]==key and r["label"]==expected,(key,r)
        for p,e in r["platform_evidence"].items():
            stats=r["details"]["platforms"][p]
            for name in ("called_depth","raw_anchored_depth","noisy_fraction","called_depth_by_strand"):
                assert stats[name]==e[name],(key,name)
            if p in (RNA,WGS) and kinds[p]!="empty":assert e["called_depth"]==40
        if key=="ont_noisy":
            v=r["details"]["platforms"]["ont"]
            assert v["raw_anchored_depth"]==28 and v["called_depth"]==20 and v["rescue_fraction"]==1
        if key in ("rna_ase","rna_nmd"):
            assert r["details"]["rna"]["nmd_or_allele_specific_expression_compatible"]
        results.append(dict(id=key,platforms=",".join(kinds),hp=hp,ablation=int(policy),expected_label=expected,
                            label=r["label"],reason_code=r["reason_code"],passed=1))
    tsv(out/"cases.tsv",tuple(results[0]),results)
    tsv(out/"truth.tsv",("id","expected_label"),[dict(id=r["id"],expected_label=r["expected_label"]) for r in results])
    assert main(["benchmark","--truth",str(out/"truth.tsv"),"--predictions",str(out/"cases.tsv"),
                 "--out-dir",str(out/"benchmark")])==0
    verify_bad_inputs(out)
    print("Phase 2 CLI cases:",len(cases))


if __name__=="__main__":
    run(Path(sys.argv[1]))
