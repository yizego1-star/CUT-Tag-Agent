"""Exercise the SSH prompt bridge using a synthetic local SSH process."""

import os
import shutil
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from cuttag_web.supercomputer_login import SupercomputerLogin, validate_destination
from cuttag_web.supercomputer_results import CONFIG
from cuttag_web.supercomputer_ssh import SOCKET, SSH_SETTINGS, SupercomputerSSH, parse_ssh_config


FAKE_SSH = """#!/usr/bin/env python3
import os
import socket
import subprocess
import sys
from pathlib import Path

args = sys.argv[1:]
if args == ['-G', '-T', 'cuttag']:
    print('hostname cluster.example.test\\nuser tester\\nport 2222')
    sys.exit(0)
if args[:2] == ['-F', '/dev/null']:
    args = args[2:]

address = args[args.index('-S') + 1]
if '-O' in args:
    operation = args[args.index('-O') + 1]
    if operation == 'exit' and Path(address).is_socket():
        Path(address).unlink()
        sys.exit(0)
    sys.exit(0 if operation == 'check' and Path(address).is_socket() else 1)
if args[0] != '-MNTf' or args[-1] not in ('cuttag', 'cluster.example.test') or 'StrictHostKeyChecking=yes' not in args:
    sys.exit(1)

for prompt, expected in [("tester's password:", b'example-password'), ('Verification code:', b'123456')]:
    for _ in range(2):
        answer = subprocess.run([os.environ['SSH_ASKPASS'], prompt], capture_output=True)
        if answer.returncode:
            sys.exit(1)
        if answer.stdout == expected + b'\\n':
            break
    else:
        sys.exit(1)

with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as control:
    control.bind(address)
"""


def fake_ssh_path(root):
    config = root / CONFIG
    config.parent.mkdir(parents=True)
    config.write_text('{"directory":"project/results"}', encoding='utf-8')
    tools = root / 'bin'
    tools.mkdir()
    fake = tools / 'ssh'
    fake.write_text(FAKE_SSH, encoding='utf-8')
    fake.chmod(0o700)
    return f"{tools}{os.pathsep}{os.environ['PATH']}"


class SupercomputerLoginTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        environment = patch.dict(os.environ, {'PATH': fake_ssh_path(self.root)})
        environment.start()
        self.addCleanup(environment.stop)
        remote = SupercomputerSSH(self.root)
        if remote.socket.parent != self.root / SOCKET.parent:
            self.addCleanup(shutil.rmtree, remote.socket.parent, ignore_errors=True)
        self.login = SupercomputerLogin(self.root)
        self.addCleanup(self.stop_login)

    def stop_login(self):
        worker = self.login.worker
        self.login.cancel()
        if worker:
            worker.join(3)

    def wait_for_prompt(self, kind, after=None):
        deadline = time.monotonic() + 4
        while time.monotonic() < deadline:
            status = self.login.status()
            prompt = status['prompt']
            if prompt and prompt['kind'] == kind and prompt['id'] != after:
                return prompt['id']
            if status['phase'] in ('failed', 'connected', 'cancelled'):
                break
            time.sleep(.01)
        self.fail(f'SSH prompt {kind} missing. Current state: {self.login.status()}')

    def test_accepts_only_the_configured_ssh_destination(self):
        for command in ('ssh cuttag', 'ssh -p 2222 tester@cluster.example.test', 'ssh tester@cluster.example.test -p 2222'):
            validate_destination(command)
        rejected = (
            'ssh cuttag id', 'ssh -o StrictHostKeyChecking=no cuttag',
            'ssh other@cluster.example.test -p 2222', 'ssh tester@cluster.example.test',
            'ssh tester@other.example.test -p 2222', 'ssh cuttag -p 22', 'ssh cuttag; id',
        )
        for command in rejected:
            with self.subTest(command=command), self.assertRaises(ValueError):
                validate_destination(command)

    def test_password_retry_then_one_time_code_on_the_same_session(self):
        self.login.start('ssh tester@cluster.example.test -p 2222')
        worker = self.login.worker
        first = self.wait_for_prompt('password')
        with self.assertRaises(ValueError):
            self.login.start('ssh cuttag')
        self.login.respond(first, 'incorrect-password')
        retry = self.wait_for_prompt('password', first)
        with self.assertRaises(ValueError):
            self.login.respond(first, 'example-password')
        self.login.respond(retry, 'example-password')
        challenge = self.wait_for_prompt('code')
        self.login.respond(challenge, '123456')
        worker.join(4)
        self.assertFalse(worker.is_alive())
        self.assertEqual(self.login.status(), {'phase': 'connected', 'message': '', 'prompt': None})
        self.assertIsNone(self.login.answer)
        socket = SupercomputerSSH(self.root).socket
        self.assertTrue(socket.is_socket())
        self.assertEqual(list(socket.parent.glob('login-*')), [])
        self.assertEqual(self.login.start('ssh cuttag')['phase'], 'connected')

    def test_cancel_clears_the_challenge_and_does_not_create_a_master(self):
        self.login.start('ssh cuttag')
        worker = self.login.worker
        prompt = self.wait_for_prompt('password')
        self.assertEqual(self.login.cancel()['phase'], 'cancelling')
        with self.assertRaises(ValueError):
            self.login.respond(prompt, 'example-password')
        worker.join(4)
        self.assertFalse(worker.is_alive())
        self.assertEqual(self.login.status()['phase'], 'cancelled')
        socket = SupercomputerSSH(self.root).socket
        self.assertFalse(socket.exists())
        self.assertEqual(list(socket.parent.glob('login-*')), [])

    def test_login_from_a_long_checkout_path(self):
        folder = self.root / ('课题组 % workbench ' * 8).strip()
        folder.mkdir()
        self.login = SupercomputerLogin(folder)
        self.addCleanup(self.stop_login)
        self.login.configure(parse_ssh_config('HostName cluster.example.test\nUser tester\nPort 2222'))
        remote = SupercomputerSSH(folder)
        self.addCleanup(shutil.rmtree, remote.socket.parent, ignore_errors=True)
        self.assertLess(len(os.fsencode(remote.socket)), 86)
        self.assertEqual(remote.socket.parent.stat().st_mode & 0o777, 0o700)
        self.login.start()
        worker = self.login.worker
        self.login.respond(self.wait_for_prompt('password'), 'example-password')
        self.login.respond(self.wait_for_prompt('code'), '123456')
        worker.join(4)
        self.assertEqual(self.login.status()['phase'], 'connected')
        self.login.disconnect()

    def test_saved_config_uses_separate_sessions_and_can_relogin(self):
        (self.root / CONFIG).unlink()
        profile = 'Host compute\n HostName cluster.example.test\n User {}\n Port 2222'
        self.login.configure(parse_ssh_config(profile.format('first')))
        original = SupercomputerSSH(self.root)
        self.assertEqual(original.settings['user'], 'first')
        self.assertEqual((self.root / SSH_SETTINGS).stat().st_mode & 0o777, 0o600)
        self.login.start()
        worker = self.login.worker
        self.login.respond(self.wait_for_prompt('password'), 'example-password')
        self.login.respond(self.wait_for_prompt('code'), '123456')
        worker.join(4)
        self.assertEqual(self.login.status()['phase'], 'connected')
        self.assertTrue(original.socket.is_socket())

        second = parse_ssh_config(profile.format('second'))
        self.login.configure(second)
        active = SupercomputerSSH(self.root)
        self.assertNotEqual(active.socket, original.socket)
        self.assertFalse(active.socket.exists())
        self.assertTrue(original.socket.is_socket())
        self.assertEqual(active.login_command()[-5:], ['-p', '2222', '-l', 'second', 'cluster.example.test'])
        self.assertEqual((self.root / SSH_SETTINGS).read_text().count('second'), 1)
        self.login.configure(parse_ssh_config(profile.format('first')))
        self.login.disconnect()
        self.assertFalse(original.socket.exists())

    def test_config_rejects_executable_directives_and_extra_hosts(self):
        basic = 'Host compute\n HostName cluster.example.test\n User tester\n Port 2222'
        for extra in ('\nProxyCommand example', '\nInclude ~/.ssh/config', '\nPassword example', '\nHost backup'):
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                parse_ssh_config(basic + extra)
