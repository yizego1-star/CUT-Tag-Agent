"""Remote HPC paths must stay POSIX paths on both Windows and macOS."""

import unittest
from pathlib import PurePosixPath

from cuttag_web.first_pass_registration import project_directory, target_directory
from cuttag_web.supercomputer_files import configured_path, task_directory


class RemotePosixPathTest(unittest.TestCase):
    def test_first_pass_uses_the_remote_project_and_batch(self):
        class FakeRemote:
            directory = None

            def read_only(self, script, **_options):
                if script.startswith('find -P'):
                    return b'E100-fixture\n'
                return b''

        remote = FakeRemote()
        settings = {'data': '/test/project/E100-fixture'}
        project = project_directory(remote, settings, None)
        self.assertEqual(project, PurePosixPath('/test/project'))
        selected = target_directory(remote, project, 'E100', '')
        self.assertEqual(str(selected), '/test/project/E100-fixture')
        with self.assertRaises(ValueError):
            target_directory(remote, project, 'E100', '/other/E100-fixture')

    def test_remote_job_directory_does_not_use_windows_separators(self):
        config = {'directory': '/test/project/results', 'rerun': {'directory': '/test/project_agent_reruns'}}
        self.assertEqual(task_directory(config), '/test/project_agent_reruns')
        with self.assertRaises(ValueError):
            configured_path(r'C:\Users\fixture\results')


if __name__ == '__main__':
    unittest.main()
