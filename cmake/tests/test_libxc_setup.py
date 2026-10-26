"""Build configuration regressions; run with python3 cmake/tests/test_libxc_setup.py."""

import pathlib
import subprocess
import sys
import tempfile
import unittest


ROOT = pathlib.Path(__file__).resolve().parents[2]


class SetupLibxcTests(unittest.TestCase):
    def setup_command(self, *options):
        return subprocess.run(
            [sys.executable, str(ROOT / 'setup'), '--show'] + list(options),
            cwd=ROOT, capture_output=True, text=True)

    def test_disabled_by_default(self):
        result = self.setup_command()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('-DENABLE_LIBXC=OFF', result.stdout)

    def test_bare_option(self):
        result = self.setup_command('--libxc')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('-DENABLE_LIBXC=ON', result.stdout)
        self.assertIn('-DENABLE_BUNDLED_LIBXC=ON', result.stdout)
        self.assertIn('-DLIBXC_MAX_DERIVATIVE_ORDER=2', result.stdout)

    def test_derivative_orders(self):
        for order in (2, 3, 4):
            with self.subTest(order=order):
                result = self.setup_command('--libxc', str(order))
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn('-DENABLE_LIBXC=ON', result.stdout)
                self.assertIn('-DLIBXC_MAX_DERIVATIVE_ORDER=' + str(order), result.stdout)

    def test_invalid_orders(self):
        for options in (('--libxc', '1'), ('--libxc', '5'), ('--libxc', 'x')):
            with self.subTest(options=options):
                self.assertNotEqual(self.setup_command(*options).returncode, 0)

    def test_removed_disable_option(self):
        result = self.setup_command('--no-libxc')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('unrecognized arguments: --no-libxc', result.stderr)

    def test_external_and_cmake_overrides(self):
        result = self.setup_command('--external-libxc', '-D', 'Libxc_DIR=/opt/libxc')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('-DENABLE_LIBXC=ON', result.stdout)
        self.assertIn('-DENABLE_BUNDLED_LIBXC=OFF', result.stdout)
        self.assertIn('-DLibxc_DIR=/opt/libxc', result.stdout)
        result = self.setup_command('--libxc', '-D', 'ENABLE_LIBXC=OFF')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertGreater(result.stdout.index('-DENABLE_LIBXC=OFF'),
                           result.stdout.index('-DENABLE_LIBXC=ON'))


class CMakeLibxcTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix='dalton-libxc-config-')
        self.addCleanup(self.temporary.cleanup)
        self.source = pathlib.Path(self.temporary.name) / 'source'
        self.build = pathlib.Path(self.temporary.name) / 'build'
        self.source.mkdir()
        # A configuration-only fixture: no dependency sources are downloaded.
        (self.source / 'CMakeLists.txt').write_text('''
cmake_minimum_required(VERSION 3.10)
project(LibxcConfiguration C)
list(APPEND CMAKE_MODULE_PATH "''' + ROOT.as_posix() + '''/cmake")
option(ENABLE_LIBXC "" OFF)
option(ENABLE_BUNDLED_LIBXC "" ON)
set(LIBXC_MAX_DERIVATIVE_ORDER 2 CACHE STRING "")
include(ConfigExternal)
include(ConfigLibxc)
# Model Dalton saving its own flags in the parent cache after ConfigLibxc.
set(CMAKE_C_FLAGS_RELEASE "-O3 -ffast-math" CACHE STRING "" FORCE)
''')

    def configure(self, *options):
        return subprocess.run(
            ['cmake', '-S', str(self.source), '-B', str(self.build)] + list(options),
            capture_output=True, text=True)

    def test_missing_submodule_and_disabled_backend(self):
        result = self.configure()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse((self.build / 'external/libxc-tmp').exists())
        result = self.configure('-DENABLE_LIBXC=ON')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('git submodule update --init external/libxc',
                      ' '.join(result.stderr.split()))
        result = self.configure('-DENABLE_LIBXC=OFF')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse((self.build / 'external/libxc-tmp').exists())

    def test_invalid_cmake_order(self):
        for order in ('1', '5', 'invalid', '2;4'):
            with self.subTest(order=order):
                result = self.configure('-DENABLE_LIBXC=ON',
                                        '-DLIBXC_MAX_DERIVATIVE_ORDER=' + order)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('must be 2, 3, or 4', result.stderr)

    def test_order_changes_preserve_libxc_compiler_flags(self):
        submodule = self.source / 'external/libxc'
        submodule.mkdir(parents=True)
        (submodule / 'CMakeLists.txt').touch()
        for order in (2, 4, 3, 2):
            with self.subTest(order=order):
                result = self.configure('-DENABLE_LIBXC=ON',
                                        '-DLIBXC_MAX_DERIVATIVE_ORDER=' + str(order))
                self.assertEqual(result.returncode, 0, result.stderr)
                command = (self.build / 'external/libxc-tmp/libxc-cfgcmd.txt').read_text()
                self.assertIn('-DMAXORDER=' + str(order), command)
                for derivative in ('VXC', 'FXC', 'KXC', 'LXC'):
                    self.assertIn('-UDISABLE_' + derivative, command)
                    self.assertNotIn('-DDISABLE_' + derivative, command)
                self.assertNotIn('-ffast-math', command)


if __name__ == '__main__':
    unittest.main()
