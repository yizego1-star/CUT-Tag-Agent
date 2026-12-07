"""Exercise the extracted portable app against a loopback SSH test server."""
import json
from pathlib import Path
import socket
import subprocess
import sys
import threading
import time
import urllib.request

import paramiko


class TestLogin(paramiko.ServerInterface):
    def get_allowed_auths(self, username):
        return 'keyboard-interactive'

    def check_auth_interactive(self, username, submethods):
        if username != 'tester':
            return paramiko.AUTH_FAILED
        return paramiko.InteractiveQuery('', '', ('Password:', False), ('Verification code:', False))

    def check_auth_interactive_response(self, responses):
        return paramiko.AUTH_SUCCESSFUL if responses == ['test-only', '000000'] else paramiko.AUTH_FAILED

    def check_channel_request(self, kind, chanid):
        return paramiko.OPEN_SUCCEEDED if kind == 'session' else paramiko.OPEN_FAILED_ADMINISTRATIVELY_PROHIBITED

    def check_channel_exec_request(self, channel, command):
        def reply():
            # Wait for the client to complete the request and send EOF.
            while channel.recv(32768):
                pass
            ok = b'find -P .' in command and b'SHA256SUMS' in command
            channel.send_exit_status(0 if ok else 1)
            channel.shutdown_write()
            channel.close()
        threading.Thread(target=reply, daemon=True).start()
        return True


def until(fn, timeout=30):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        try:
            value = fn()
            if value:
                return value
        except (OSError, ValueError):
            pass
        time.sleep(.1)
    raise RuntimeError(f'Timed out: {fn}')


def main():
    root = Path(sys.executable).parent.parent
    local = root / '.local'
    local.mkdir(exist_ok=True)
    with socket.socket() as listener:
        listener.bind(('127.0.0.1', 0))
        listener.listen()
        key = paramiko.RSAKey.generate(2048)
        host = dict(hostname='127.0.0.1', port=listener.getsockname()[1], fingerprints=[key.fingerprint])
        pin_file = local / 'windows_server.json'
        pin_file.write_text(json.dumps(host))
        (local / 'supercomputer_results.json').write_text(json.dumps({'directory': 'test/results'}))

        def serve():
            while True:
                try:
                    conn, _ = listener.accept()
                except OSError:
                    return
                def handle(conn):
                    with paramiko.Transport(conn) as transport:
                        transport.add_server_key(key)
                        transport.start_server(server=TestLogin())
                        channels = []
                        while transport.is_active():
                            chan = transport.accept(.2)
                            if chan is not None:
                                channels.append(chan)
                threading.Thread(target=handle, args=(conn,), daemon=True).start()
        threading.Thread(target=serve, daemon=True).start()
        p = subprocess.Popen(['cmd.exe', '/d', '/c', '启动工作台.cmd', '--port', '0', '--demo'], cwd=root)
        try:
            port = until(lambda: (local / 'workbench.lock').read_text().strip())
            origin = f'http://127.0.0.1:{port}'
            def api(path, body=None):
                req = urllib.request.Request(origin + '/api/' + path,
                        data=None if body is None else json.dumps(body).encode(),
                        headers={'Content-Type': 'application/json', 'Origin': origin})
                with urllib.request.urlopen(req, timeout=10) as res:
                    return json.load(res)
            assert until(lambda: api('health')['status']) == 'ok'
            assert 'synthetic-demo' in api('result-packages')['packages']
            assert api('result-packages/synthetic-demo/synthetic-target')
            base = 'supercomputer-results'
            initial = api(base)
            assert initial['team_login'] and initial['connection'] == 'disconnected'
            config = initial['config'].replace('    User ', '    User tester')
            ssh = base + '/ssh/'
            api(ssh + 'connect', {'config': config})
            for kind, answer in [('password', 'test-only'), ('code', '000000')]:
                challenge = until(lambda: api(base)['login']['prompt'])
                assert challenge['kind'] == kind
                api(ssh + 'respond', {'prompt_id': challenge['id'], 'response': answer})
            until(lambda: api(base)['connection'] == 'connected')
            sync = api(base + '/sync', {})
            assert not sync.get('errors'), sync
            second = subprocess.run(['cmd.exe', '/d', '/c', '启动工作台.cmd'], cwd=root, timeout=20,
                                    capture_output=True, stdin=subprocess.DEVNULL)
            assert b'Traceback' not in second.stderr, second.stderr
            assert second.returncode == 0 and (local / 'workbench.lock').read_text().strip() == port
            api(ssh + 'disconnect', {})
            assert api(base)['connection'] == 'disconnected'
            pin_file.write_text(json.dumps({**host, 'fingerprints': ['SHA256:wrong']}))
            api(ssh + 'connect', {'config': config})
            state = until(lambda: (s if (s := api(base)['login'])['phase'] == 'failed' else None))
            assert '指纹' in state['message'] and not state.get('prompt'), state
            print('Portable startup, sample, password, OTP, SSH sync, second launch, disconnect and pin rejection passed.')
        finally:
            subprocess.run(['taskkill', '/F', '/T', '/PID', str(p.pid)], capture_output=True)
            p.wait(timeout=10)


if __name__ == '__main__':
    main()
