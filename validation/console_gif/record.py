"""Run a driver in a pseudo-terminal and save every chunk of output with its time: the raw material of the README's console gif."""
import base64, fcntl, json, os, pty, select, struct, sys, termios, time
COLS, ROWS = 100, 30
out_path = sys.argv[1]
pid, fd = pty.fork()
if pid == 0:
    fcntl.ioctl(0, termios.TIOCSWINSZ, struct.pack('HHHH', ROWS, COLS, 0, 0))
    env = dict(os.environ, TERM='xterm-256color', COLORTERM='', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1')
    for k in ('NO_COLOR', 'FIREFLY_PLAIN'):
        env.pop(k, None)
    os.execvpe('sys.executable', ['python', '-u', 'run.py'], env)
start = time.time()
with open(out_path, 'w') as f:
    while True:
        r, _, _ = select.select([fd], [], [], 1.0)
        if fd in r:
            try:
                data = os.read(fd, 65536)
            except OSError:
                break
            if not data:
                break
            f.write(json.dumps([round(time.time() - start, 3), base64.b64encode(data).decode()]) + '\n'); f.flush()
        else:
            try:
                done, _ = os.waitpid(pid, os.WNOHANG)
            except ChildProcessError:
                break
            if done:
                break
print('finished after', round(time.time() - start), 's')
