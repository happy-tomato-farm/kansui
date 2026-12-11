# -*- coding: utf-8 -*-
"""browser_memory.py（葉の枚数・葉1枚の面積を端末に覚えさせる部品）の試験。

使い方：  py tests/test_browser_memory.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from browser_memory import key_and_value, merge_newer, parse_remembered  # noqa: E402


def entry(value, at=1.0, day="12/11"):
    return {"value": value, "at": at, "day": day}


def test_正しい書き置きはそのまま使う():
    good, bad = parse_remembered({"leaves": entry(20.5), "leaf_area": entry(0.14)})
    assert good == {"leaves": entry(20.5), "leaf_area": entry(0.14)}
    assert bad == []


def test_空の書き置きは何も使わない():
    assert parse_remembered({}) == ({}, [])


def test_範囲の外やこわれた値は使わずに知らせる():
    for broken in (99, 7.9, None, "20", True, float("nan")):
        good, bad = parse_remembered({"leaves": entry(broken)})
        assert good == {} and len(bad) == 1, broken
    for broken in (20.5, None, [], {"value": 20.5}):      # 時刻が無い・形が違う
        good, bad = parse_remembered({"leaves": broken})
        assert good == {} and len(bad) == 1, broken
    good, bad = parse_remembered(None)                    # 全体がこわれている
    assert good == {} and len(bad) == 1


def test_片方がこわれていてももう片方は使う():
    good, bad = parse_remembered({"leaves": entry(99), "leaf_area": entry(0.14)})
    assert good == {"leaf_area": entry(0.14)} and len(bad) == 1


def test_知らない項目は無視する():
    assert parse_remembered({"気温": entry(20)}) == ({}, [])


def test_新しいほうを残す():
    old, new = entry(18.0, at=1.0), entry(20.0, at=2.0)
    assert merge_newer({"leaves": old}, {"leaves": new}) == {"leaves": new}
    assert merge_newer({"leaves": new}, {"leaves": old}) == {"leaves": new}
    area = entry(0.14)
    assert merge_newer({"leaves": old}, {"leaf_area": area}) == {
        "leaves": old, "leaf_area": area}


def test_覚えている値があれば欄を作り直す():
    assert key_and_value("leaves", "leaves_2026-12-11", None, 16.0) == (
        "leaves_2026-12-11", 16.0)
    assert key_and_value("leaves", "leaves_2026-12-11", entry(20.5), 16.0) == (
        "leaves_remembered", 20.5)


if __name__ == "__main__":
    tests = [f for n, f in sorted(globals().items()) if n.startswith("test_")]
    for test in tests:
        test()
        print("OK", test.__name__)
    print(f"{len(tests)} 件すべて合格")
