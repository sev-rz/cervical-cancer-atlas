import sys; sys.path.insert(0, "src")
from cervatlas.annotate import AUTHOR_LABELS, map_author_label


def test_exact_labels():
    for k, v in AUTHOR_LABELS.items():
        assert map_author_label(k) == v


def test_substring_traps():
    assert map_author_label("malignant cell") == "epithelial"      # contains "t cell"
    assert map_author_label("plasmacytoid dendritic cell") == "myeloid"   # contains "plasma"
    assert map_author_label("some new T cell") == "T_NK"
