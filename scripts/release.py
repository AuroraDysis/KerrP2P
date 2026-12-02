# ut

import os
import glob
import shutil
import subprocess

SOURCE_PATH = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../'))

def release_on_windows():
    release_source_path = os.path.join(SOURCE_PATH, 'out/build/x64-Release')
    if not os.path.exists(release_source_path):
        print('Release path not found: ', release_source_path)
        return

    # both suites must come from this build: a stale copy left in Release/ must not pass for a missing one
    suites = ['tests.exe', 'radial_tests.exe']
    for name in suites:
        if not os.path.isfile(os.path.join(release_source_path, name)):
            raise SystemExit(f'{name} not built in {release_source_path}')

    release_dest_path = os.path.join(SOURCE_PATH, 'Release')
    os.makedirs(release_dest_path, exist_ok=True)

    types = ['*.dll', '*.exe', '*.pyd']
    for t in types:
        files = glob.iglob(os.path.join(release_source_path, t))
        for file in files:
            if os.path.isfile(file):
                shutil.copy2(file, release_dest_path)
                print('Copied: ', file)
        print('Release files copied to: ', release_dest_path)

    # run test
    test_data_path = os.path.join(SOURCE_PATH, "tests\data")
    print('Running tests...')
    print("Test data path: ", test_data_path)
    # argument lists, so a path with spaces needs no quoting; a failing suite fails the release
    for name in suites:
        args = ['--data_path', test_data_path] if name == 'tests.exe' else []
        subprocess.run([os.path.join(release_source_path, name)] + args, check=True)

if __name__ == '__main__':
    if os.name == 'nt':
        release_on_windows()
