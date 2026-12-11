import os


def get_submodule_paths():
    '''
    Get paths to vendored code so that we can exclude them from things like
    check_test_name.py, check_unicode.py, etc.
    '''
    root_directory = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))
    vendored_paths = [
        'doc/source/_static/scipy-mathjax',
        'subprojects',
        'scipy/_external',
    ]
    return [os.path.join(root_directory, path) for path in vendored_paths]


if __name__ == "__main__":
    print('\n'.join(get_submodule_paths()))
