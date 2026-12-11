"""Runs a command and reports what /usr/bin/time -v would: wall, user, sys, CPU %, peak RSS,
plus the most threads seen (sampled from /proc every 10 ms). JSON to stderr's last line.
Usage: python3 rusage.py OUT.json cmd args..."""
import json, os, sys, time, subprocess
t0 = time.perf_counter()
p = subprocess.Popen(sys.argv[2:])
th = 0
while True:
    pid, status, ru = os.wait4(p.pid, os.WNOHANG)
    if pid: break
    try:
        for l in open(f'/proc/{p.pid}/status'):
            if l.startswith('Threads:'): th = max(th, int(l.split()[1]))
    except OSError: pass
    time.sleep(0.01)
wall = time.perf_counter() - t0
r = dict(wall_s=wall, user_s=ru.ru_utime, sys_s=ru.ru_stime, cpu_pct=100 * (ru.ru_utime + ru.ru_stime) / wall,
         max_rss_mb=ru.ru_maxrss / 1024, threads=th, status=status)
json.dump(r, open(sys.argv[1], 'w')); print(r, file=sys.stderr)
