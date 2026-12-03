#!/usr/bin/env python3
"""Pass one OpenSSH prompt and its answer over the private local socket."""

import os
import socket
import sys


def main():
    address = os.environ.get('CUTTAG_SSH_PROMPT_SOCKET')
    if not address or len(sys.argv) != 2 or os.environ.get('SSH_ASKPASS_PROMPT') == 'confirm':
        return 1
    try:
        with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as bridge:
            bridge.settimeout(185)
            bridge.connect(address)
            bridge.sendall(sys.argv[1].encode('utf-8', errors='replace')[:2048])
            bridge.shutdown(socket.SHUT_WR)
            with bridge.makefile('rb') as stream:
                answer = stream.read(1025)
        if not 1 <= len(answer) <= 1024:
            return 1
        sys.stdout.buffer.write(answer + b'\n')
        return 0
    except OSError:
        return 1


if __name__ == '__main__':
    sys.exit(main())
