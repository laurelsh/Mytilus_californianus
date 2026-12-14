"""Reviewed launcher helpers, reused from the successful input reconstruction."""
from __future__ import annotations

import argparse

import datetime as dt

import hashlib

import json

import os

from pathlib import Path

import shutil

import signal

import subprocess

import sys

import tarfile

import tempfile

def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True)+'\n')

def run_logged(command, path):
    print('Running:', ' '.join(command), flush=True)
    with path.open('x') as log:
        proc = subprocess.Popen(command, stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, errors='replace', bufsize=1, start_new_session=True)
        try:
            for line in proc.stdout:
                print(line, end='', flush=True)
                log.write(line)
                log.flush()
            return proc.wait()
        except BaseException:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGINT)
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGTERM)
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait()
            raise
        finally:
            proc.stdout.close()

def choose_r_command():
    explicit = os.environ.get('PEERJ_RSCRIPT', '')
    if explicit:
        exe = Path(explicit).expanduser().resolve(strict=True)
        if not exe.is_file() or not os.access(exe, os.X_OK):
            raise ValueError('PEERJ_RSCRIPT is not executable')
        return [str(exe)]
    conda = shutil.which('conda')
    if conda:
        return [conda, 'run', '--no-capture-output', '-n',
                os.environ.get('PEERJ_R_ENV', 'r'), 'Rscript']
    exe = shutil.which('Rscript')
    if exe:
        return [exe]
    raise RuntimeError('Rscript and conda were not found.')

def pack_reports(output):
    allowed = {'.txt', '.json', '.tsv', '.csv', '.log', '.vcf'}
    selected, omitted = [], []
    total = 0
    limit = 20*1024*1024
    for path in sorted(output.rglob('*')):
        if path.is_symlink() or not path.is_file():
            continue
        rel = str(path.relative_to(output))
        size = path.stat().st_size
        relative_parts = path.relative_to(output).parts
        is_regional_data = relative_parts[:2] == ('regional_analysis', 'data')
        if (not is_regional_data and (path.suffix.lower() in allowed or path.name.lower().endswith(('.tsv.gz','.csv.gz'))) and '.partial' not in path.name
                and size <= limit and total+size <= 80*1024*1024):
            selected.append(path)
            total += size
        else:
            omitted.append({'path': rel, 'size_bytes': size,
                            'reason': 'Generated data or report exceeds archive limits'})
    inventory = output/'return_archive_inventory.json'
    write_json(inventory, {'included_files': [str(p.relative_to(output)) for p in selected],
        'excluded_files_remain_on_cluster': omitted,
        'large_source_inputs_never_added': True,
        'max_report_file_bytes': limit, 'max_report_total_bytes': 80*1024*1024})
    if inventory not in selected:
        selected.append(inventory)
    archive = Path(str(output)+'.reports.tar.gz')
    with tarfile.open(archive, mode='x:gz') as tar:
        for path in selected:
            tar.add(path, arcname=str(path.relative_to(output)), recursive=False)
    return archive
