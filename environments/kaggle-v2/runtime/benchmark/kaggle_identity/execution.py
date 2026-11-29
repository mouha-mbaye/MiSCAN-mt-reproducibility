import os, platform, shutil, subprocess, time
from pathlib import Path
from verify_inputs import table, write
OPTIONS = ['-x', 'sr', '-c', '--cs=short', '--secondary=yes', '-N', '20']

def diagnostics(output):
    memory = dict(line.split(':', 1) for line in Path('/proc/meminfo').read_text().splitlines())
    disk = shutil.disk_usage(output)
    available = int(memory['MemAvailable'].split()[0]) * 1024
    limit, current = 'UNKNOWN', 'UNKNOWN'
    cg = Path('/sys/fs/cgroup')
    if (cg / 'memory.max').is_file() and (cg / 'memory.current').is_file():
        raw = (cg / 'memory.max').read_text().strip()
        current = int((cg / 'memory.current').read_text().strip())
        if raw != 'max':
            limit = int(raw)
            available = min(available, max(0, limit-current))
    return dict(available_ram=memory['MemAvailable'].strip(), total_ram=memory['MemTotal'].strip(),
                effective_available_ram_bytes=available, cgroup_memory_limit_bytes=limit,
                cgroup_memory_current_bytes=current,
                available_disk_bytes=disk.free, visible_cpu_count=os.cpu_count(),
                cpu_model=next((line.split(':', 1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines()
                                if line.startswith('model name')), 'UNKNOWN'),
                gpu_used=False, platform=platform.platform(), scientific_execution_network_used=False,
                minimap2_threads='native default (3); no -t override',
                manual_preparation='attach locked inputs, verified binary; prepare pinned R/dplyr environment')


def timed(command, native, stage, stdout=None):
    time_bin = Path(os.environ['IDENTITY_NUMT_GNU_TIME'])
    if not time_bin.is_absolute() or not time_bin.is_file() or not os.access(time_bin, os.X_OK):
        raise ValueError('Verified GNU time executable required at an absolute path')
    timing = native / (stage + '.time.txt')
    log = native / (stage + '.log')
    wrapped = [str(time_bin), '-f', 'wall_seconds=%e\nmax_rss_kb=%M', '-o', str(timing)] + command
    start = time.perf_counter()
    with log.open('w') as stderr:
        if stdout is None:
            result = subprocess.run(wrapped, stdout=stderr, stderr=stderr)
        else:
            with Path(stdout).open('w') as out:
                result = subprocess.run(wrapped, stdout=out, stderr=stderr)
    elapsed = time.perf_counter() - start
    values = dict(line.split('=', 1) for line in timing.read_text().splitlines() if '=' in line)
    rows = table(native.parent / 'identity_runtime_metrics.tsv') if (native.parent / 'identity_runtime_metrics.tsv').exists() else []
    rows.append(dict(stage=stage, wall_seconds=elapsed, max_rss_kb=int(values['max_rss_kb']),
                     exit_code=result.returncode, **diagnostics(native.parent)))
    write(native.parent / 'identity_runtime_metrics.tsv', rows)
    if result.returncode:
        raise RuntimeError('Stage failed; partial output cannot establish no hit: ' + stage)


def validate_paf(path, query):
    identifiers = {line[1:].split()[0] for line in Path(query).read_text().splitlines() if line.startswith('>')}
    count = 0
    for line in Path(path).read_text().splitlines():
        f = line.split('\t')
        if len(f) < 12 or f[0] not in identifiers or not 0 <= int(f[2]) < int(f[3]) <= int(f[1]):
            raise ValueError('Malformed or unauthorized PAF query')
        if f[4] not in ('+', '-') or not 0 <= int(f[7]) < int(f[8]) <= int(f[6]):
            raise ValueError('Invalid PAF strand/reference coordinates')
        if not any(tag.startswith('cg:Z:') for tag in f[12:]):
            raise ValueError('Missing base-level alignment evidence')
        count += 1
    if not count:
        raise ValueError('Empty full-reference PAF is not accepted as a completed identity observation')

