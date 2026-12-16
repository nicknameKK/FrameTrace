"""Build from a small allowlist, compare two clean builds and verify the core inside both distributions."""
from __future__ import annotations

from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from email.parser import BytesParser
import tarfile
import gzip
import io
import sys
import os
import shutil
import hashlib
import subprocess
import csv
import base64
import re

HERE = Path(__file__).resolve().parent
LOCK = "benchmarks/tier1/phase21.sha256"
EXPECTED = "83749c8c98c725221e668013454b8d97fb6fbc357a192b497d5bfbf42340d048"
FIXED = 1797292800
NAME = 'frametrace-2.1.0'
FILES = ('LICENSE','pyproject.toml','MANIFEST.in','README.md','VALIDATION.md','config/defaults.toml',LOCK,
         'docs/CLI_REFERENCE.md','docs/USER_GUIDE.zh-CN.md','examples/smoke.py','build_dist.py')
CORE = tuple('src/frametrace/'+n+'.py' for n in
             ('__init__','__main__','cli','evidence','scan','score','triage'))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def must(ok, message):
    if not ok:
        raise RuntimeError(message)


def clean_member(path, contents):
    p = PurePosixPath(path)
    must(not p.is_absolute() and '..' not in p.parts and '\\' not in path, path)
    must(not re.search(rb'(?i)(/gss[0-9]/|[/]home[/][^/\s]+/|[c-f]:[\\/]users[\\/]|[.]ssh[/]|-{5}BEGIN [^\n]*PRIVATE KEY|172\.\d+\.\d+\.\d+)', contents), 'private path in '+path)
    must(not p.name.endswith(('.bam','.fa','.fastq','.fq','.bai','.pem','.key','.log','.pyc')), path)


def inputs():
    selected=FILES+CORE+tuple(sorted(str(p.relative_to(HERE).as_posix()) for p in (HERE/'tests').glob('*.py')))
    src = {p:(HERE/p).read_bytes() for p in selected}
    must(sha(src[LOCK])==EXPECTED,'release lock changed')
    hashes = {n:h for h,n in (l.split('  ',1) for l in src[LOCK].decode().splitlines())}
    must(set(hashes)==set(CORE)|{'config/defaults.toml'},'expected eight files')
    for p,h in hashes.items():
        must(sha(src[p])==h,'core drift '+p)
    for p,b in src.items():
        clean_member(p,b)
    return src


def normalize_sdist(path):
    # Preserve all file bytes, remove host-specific tar ownership and timestamps.
    with tarfile.open(path, 'r:gz') as raw:
        must(all(m.isfile() or m.isdir() for m in raw.getmembers()),'unexpected source link')
        items={m.name:raw.extractfile(m).read() for m in raw if m.isfile()}
    with path.open('wb') as f, gzip.GzipFile(filename='', mode='wb',fileobj=f,mtime=FIXED) as gz, \
            tarfile.open(fileobj=gz,mode='w',format=tarfile.PAX_FORMAT) as out:
        for name,data in sorted(items.items()):
            entry=tarfile.TarInfo(name)
            entry.size,entry.mtime,entry.mode=len(data),FIXED,0o644
            out.addfile(entry, io.BytesIO(data))


def make(src,tmp):
    for p,b in src.items():
        file=tmp/p
        file.parent.mkdir(exist_ok=True,parents=True)
        file.write_bytes(b)
    env=dict(os.environ,SOURCE_DATE_EPOCH=str(FIXED),PYTHONHASHSEED='0',PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1')
    for flag in ('--wheel','--sdist'):
        subprocess.run([sys.executable,'-B','-m','build','--no-isolation',flag],env=env,cwd=tmp,check=True)
    dist=tmp/'dist'
    wheel=dist/(NAME+'-py3-none-any.whl')
    sdist=dist/(NAME+'.tar.gz')
    normalize_sdist(sdist)
    with tarfile.open(sdist,'r:gz') as archive:
        names={m.name.removeprefix(NAME+'/'):m for m in archive}
        for n,m in names.items():
            must(m.name.startswith(NAME+'/'),'sdist root')
            clean_member(n,archive.extractfile(m).read())
        for n,b in src.items():
            must(archive.extractfile(names[n]).read()==b,'sdist member changed '+n)
    with ZipFile(wheel) as archive:
        names=archive.namelist()
        must(len(set(names))==len(names),'repeated wheel member')
        for n in names:clean_member(n,archive.read(n))
        for p in CORE:
            must(archive.read(p[4:])==src[p],'wheel core changed '+p)
        cfg=NAME+'.data/data/share/frametrace/defaults.toml'
        must(archive.read(cfg)==src['config/defaults.toml'],'wheel config changed')
        meta=NAME+'.dist-info/'
        info=BytesParser().parsebytes(archive.read(meta+'METADATA'))
        must(info['License-Expression']=='MIT','license metadata')
        must(archive.read(meta+'licenses/LICENSE')==src['LICENSE'],'wheel license')
        must(info['Version']=='2.1.0' and info['Name'].lower()=='frametrace','metadata')
        must(b'frametrace = frametrace.cli:main' in archive.read(meta+'entry_points.txt'),'CLI')
        seen=set()
        for name,digest,length in csv.reader(io.StringIO(archive.read(meta+'RECORD').decode())):
            seen.add(name)
            if name==meta+'RECORD':continue
            b=archive.read(name)
            v=base64.urlsafe_b64encode(hashlib.sha256(b).digest()).rstrip(b'=').decode()
            must(digest=='sha256='+v and int(length)==len(b),'wheel record '+name)
        must(seen==set(names),'wheel coverage')
    return {f.name:f.read_bytes() for f in (wheel,sdist)}


if __name__=='__main__':
    src=inputs()
    with TemporaryDirectory() as td:
        root=Path(td)
        result=make(src,root/'one')
        must(result==make(src,root/'two'),'non-reproducible builds')
    out=HERE/'dist'
    out.mkdir(exist_ok=True)
    for n,b in result.items():
        path=out/n
        if path.exists():
            must(path.read_bytes()==b,'different prior artifact: use a new build directory')
        else:
            path.write_bytes(b)
    manifest=''.join(f'{sha(b)}  {name}\n' for name,b in sorted(result.items()))
    (out/'SHA256SUMS.txt').write_bytes(manifest.encode())
    print('Two builds identical. Both packages contain all eight frozen files.')
    print(manifest)
