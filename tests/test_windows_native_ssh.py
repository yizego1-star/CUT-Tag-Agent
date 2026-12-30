"""Exercise the Windows SSH implementation using a local synthetic server.

Run with CUTTAG_NATIVE_SSH_INTEGRATION=1 when Paramiko and loopback sockets
are available. No hospital connection, credentials or samples are used.
"""

import base64
import hashlib
import importlib.util
import json
import os
import shutil
import socket
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch


ENABLED = os.environ.get('CUTTAG_NATIVE_SSH_INTEGRATION') == '1'
HAS_PARAMIKO = importlib.util.find_spec('paramiko') is not None

if HAS_PARAMIKO:
    import paramiko


@unittest.skipUnless(ENABLED and HAS_PARAMIKO, 'requires Paramiko and an explicitly enabled loopback test')
class WindowsNativeSSHTest(unittest.TestCase):
    def setUp(self):
        from cuttag_web.supercomputer_ssh import SupercomputerSSH

        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        (self.root / '.local').mkdir()
        self.listener = socket.socket()
        self.listener.bind(('127.0.0.1', 0))
        self.listener.listen()
        self.addCleanup(self.listener.close)
        self.key = paramiko.RSAKey.generate(2048)
        digest = base64.b64encode(hashlib.sha256(self.key.asbytes()).digest()).decode().rstrip('=')
        self.fingerprint = 'SHA256:' + digest
        self.settings = {'host': 'cuttag', 'hostname': '127.0.0.1', 'user': 'fixture',
                         'port': self.listener.getsockname()[1]}
        self.pin(self.fingerprint)
        self.connections = []

        def listen():
            while True:
                try:
                    client, _ = self.listener.accept()
                except OSError:
                    return
                thread = threading.Thread(target=self.serve, args=(client,), daemon=True)
                thread.start()

        threading.Thread(target=listen, daemon=True).start()
        original = SupercomputerSSH.__init__

        self.transport_native = True
        test = self
        def choose_transport(instance, root):
            original(instance, root)
            instance.native = test.transport_native
        patcher = patch.object(SupercomputerSSH, '__init__', choose_transport)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.addCleanup(self.close_connections)

    def pin(self, fingerprint):
        (self.root / '.local/windows_server.json').write_text(json.dumps({
            'hostname': '127.0.0.1', 'port': self.settings['port'], 'fingerprints': [fingerprint]}))

    def close_connections(self):
        for connection in self.connections:
            connection.close()

    def serve(self, client):
        class Server(paramiko.ServerInterface):
            def get_allowed_auths(self, username):
                return 'keyboard-interactive'

            def check_auth_interactive(self, username, submethods):
                if username != 'fixture':
                    return paramiko.AUTH_FAILED
                return paramiko.InteractiveQuery('', '', ('Password:', False), ('Verification code:', False))

            def check_auth_interactive_response(self, responses):
                return (paramiko.AUTH_SUCCESSFUL if responses == ['fixture-password', '123456']
                        else paramiko.AUTH_FAILED)

            def check_channel_request(self, kind, chanid):
                return (paramiko.OPEN_SUCCEEDED if kind == 'session'
                        else paramiko.OPEN_FAILED_ADMINISTRATIVELY_PROHIBITED)

            def check_channel_exec_request(self, channel, command):
                def reply():
                    try:
                        data = bytearray()
                        while chunk := channel.recv(32768):
                            data.extend(chunk)
                        if b'fixture-upload' in command:
                            channel.sendall(hashlib.sha256(data).hexdigest().encode())
                            channel.send_exit_status(0)
                        elif b'fixture-read' in command:
                            channel.sendall(b'checked:' + data)
                            channel.send_stderr(b'fixture-stderr')
                            channel.send_exit_status(0)
                        else:
                            channel.send_exit_status(2)
                        channel.shutdown_write()
                    except (OSError, EOFError):
                        pass
                    finally:
                        channel.close()

                threading.Thread(target=reply, daemon=True).start()
                return True

        try:
            transport = paramiko.Transport(client)
            self.connections.append(transport)
            transport.add_server_key(self.key)
            transport.start_server(server=Server())
            channels = []
            while transport.is_active():
                channel = transport.accept(.2)
                if channel is not None:
                    channels.append(channel)
        except (OSError, EOFError, paramiko.SSHException):
            pass

    def wait_for(self, predicate):
        deadline = time.monotonic() + 15
        while time.monotonic() < deadline:
            result = predicate()
            if result:
                return result
            time.sleep(.02)
        self.fail('等待本地 SSH 测试服务超时')

    def test_password_code_remote_read_and_disconnect(self):
        from cuttag_web.supercomputer_files import RemoteDirectory
        from cuttag_web.supercomputer_login import SupercomputerLogin

        login = SupercomputerLogin(self.root)
        login.configure(self.settings)
        login.start('ssh cuttag')
        for kind, answer in (('password', 'fixture-password'), ('code', '123456')):
            prompt = self.wait_for(lambda: (p if (p := login.status().get('prompt'))
                                            and p['kind'] == kind else None))
            login.respond(prompt['id'], answer)
        self.wait_for(lambda: login.status()['phase'] == 'connected')
        remote = RemoteDirectory(self.root, 'test/results')
        self.assertTrue(remote.connected())
        result = remote.execute('fixture-read', timeout=5, data=b'payload')
        self.assertEqual(result.returncode, 0)
        self.assertEqual(result.stdout, b'checked:payload')
        self.assertIn(b'fixture-stderr', result.stderr)
        from cuttag_web.matched import bundle
        payload = bundle()
        upload = remote.execute('fixture-upload', timeout=45, data=payload)
        self.assertEqual(upload.returncode, 0)
        self.assertEqual(upload.stdout.decode(), hashlib.sha256(payload).hexdigest())
        with ThreadPoolExecutor(max_workers=5) as pool:
            reads = list(pool.map(lambda _: remote.read_only('fixture-read', timeout=5, error='测试读取失败'),
                                  range(10)))
        self.assertEqual(reads, [b'checked:'] * 10)
        other = remote.execute('unknown-test-command', timeout=5)
        self.assertEqual(other.returncode, 2)
        login.disconnect()
        self.assertFalse(remote.connected())

    @unittest.skipUnless(os.name == 'posix' and shutil.which('ssh'), 'requires system OpenSSH')
    def test_openssh_loopback_and_large_payload(self):
        # Only the test server key in this private temp folder is used. Never change ~/.ssh.
        from cuttag_web.supercomputer_ssh import SupercomputerSSH
        self.transport_native = False
        hosts = self.root / 'test_known_hosts'
        hosts.write_text(f'[127.0.0.1]:{self.settings["port"]} {self.key.get_name()} {self.key.get_base64()}\n')
        original = SupercomputerSSH.login_command
        def command(remote):
            args = original(remote)
            return [args[0], '-o', f'UserKnownHostsFile="{hosts}"', '-o', 'GlobalKnownHostsFile=/dev/null',
                    '-o', 'IdentityAgent=none', '-o', 'PubkeyAuthentication=no', *args[1:]]
        with patch.object(SupercomputerSSH, 'login_command', command):
            self.test_password_code_remote_read_and_disconnect()

    def test_server_fingerprint_is_checked_before_credentials(self):
        from cuttag_web.supercomputer_login import SupercomputerLogin

        self.pin('SHA256:incorrect-test-fingerprint')
        login = SupercomputerLogin(self.root)
        login.configure(self.settings)
        login.start('ssh cuttag')
        status = self.wait_for(lambda: (s if (s := login.status())['phase'] == 'failed' else None))
        self.assertIn('指纹', status['message'])
        self.assertIsNone(status['prompt'])


if __name__ == '__main__':
    unittest.main()
