import os
import sys

import matplotlib
import pytest

matplotlib.use('Agg')

BIN_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))
TESTS_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, BIN_DIR)
sys.path.insert(0, TESTS_DIR)


@pytest.fixture
def synthetic():
    from generate_test_data import make_textured_image
    return make_textured_image(size=120, border=20, seed=0)
