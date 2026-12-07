"""A process-lifetime lock. Keep the port at the beginning of the file readable."""
import errno
import os


def lock_workspace(stream):
    if os.name == 'nt':
        import msvcrt
        stream.seek(64)
        try:
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError as exc:
            if exc.errno in (errno.EACCES, errno.EDEADLK):
                raise BlockingIOError from exc
            raise
        finally:
            stream.seek(0)
    else:
        import fcntl
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
