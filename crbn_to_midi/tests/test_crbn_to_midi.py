import importlib


def test_crbn_to_midi():
    assert importlib.import_module("crbn_to_midi") is not None
