import pytest

from transit_tools import get_light_curve


class Row:
    def download(self):
        return "light curve"


def test_tries_catalog_number_first_and_survives_a_failure():
    asked, waits = [], []

    def search(name, **_):
        asked.append(name)
        if len(asked) < 4:
            raise RuntimeError("Request failed")
        return [Row()]

    assert get_light_curve("Pi Mensae", search, sleep=waits.append) == "light curve"
    assert asked[:2] == ["TIC 261136679", "Pi Mensae"] and waits == [5]


def test_gives_up_with_a_clear_message():
    def search(name, **_):
        raise RuntimeError("Request failed")

    with pytest.raises(SystemExit, match="not answering"):
        get_light_curve("Pi Mensae", search, sleep=lambda s: None)


def test_a_star_without_data_is_reported_once():
    calls = []
    with pytest.raises(SystemExit, match="No two-minute"):
        get_light_curve("Nowhere", lambda n, **k: calls.append(n) or [], sleep=lambda s: None)
    assert calls == ["Nowhere"]
