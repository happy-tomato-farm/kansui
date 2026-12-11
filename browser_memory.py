# -*- coding: utf-8 -*-
"""スマホ（ブラウザ）に、前に入れた値を覚えさせる部品。

【何のために要るのか】（2026-12-11 ユーザー依頼）
Streamlit の画面に入れた値は、開いているあいだしか残らない。
閉じる・12時間で眠る・公開し直す、のどれでも既定値に戻ってしまう。
そこで「葉の枚数」と「葉1枚の面積」の2つだけ、ブラウザの localStorage
（＝その端末の中にある、サイトごとの小さな書き置き場所）に残す。

【しくみ】
    1. 画面が開くと、こちらから「前の値を教えて」とブラウザに頼む（合言葉つき）
    2. ブラウザ側の JavaScript が書き置きを読んで返し、画面が計算し直される
    3. 値を打ち替えると、ブラウザに書き置かせる

【覚えるのは端末ごと】
スマホで入れた値はスマホに、パソコンで入れた値はパソコンに残る。

【合言葉（token）が要る理由】
スマホの画面を消してしばらくすると通信が切れ、つなぎ直すときにブラウザが
「朝に返した古い答え」をもう一度送ってくることがある。
合言葉がいまのものと違う答えは捨てて、読み直させる。
"""

from __future__ import annotations

import math
import time
import uuid

import streamlit as st

#: 部品の名前（session_state の鍵にもなる）。
COMPONENT_KEY = "htf_kansui_memory"

#: 覚える項目と、受け付ける範囲（入力欄の min_value・max_value と同じ）。
#: ★増やすときは、ユーザーに確認すること（この2つだけ、という指定）。
REMEMBERED_RANGES = {
    "leaves": (8.0, 48.0),      # 葉の枚数 [枚/m²]
    "leaf_area": (0.06, 0.22),  # 葉1枚の面積 [m²]
}

# ブラウザの中で動く側。
#   data.token … 合言葉。まだ答えていない合言葉なら、書き置きを読んで返す
#   data.ask   … true のときだけ返す
#   data.write … 書き置く値。項目ごとに、時刻（at）が新しいほうを残す
_JS = """
const STORE = "htf_kansui_v1";
let answered = null;   // 同じ合言葉に2度答えない（画面が計算し続けるのを防ぐ）

function readStore() {
  const text = window.localStorage.getItem(STORE);
  return text ? JSON.parse(text) : {};
}

export default function (component) {
  const { data, setStateValue } = component;
  if (!data) return;

  const answer = (body) => {
    if (!data.ask || answered === data.token) return;
    answered = data.token;
    setStateValue("loaded", { token: data.token, ...body });
  };

  try {
    const stored = readStore();
    if (data.write) {
      let changed = false;
      for (const [name, entry] of Object.entries(data.write)) {
        const old = stored[name];
        if (!old || !(old.at >= entry.at)) { stored[name] = entry; changed = true; }
      }
      if (changed) window.localStorage.setItem(STORE, JSON.stringify(stored));
    }
    answer({ values: stored });
  } catch (error) {
    answer({ error: String(error) });
  }
}
"""


def parse_remembered(raw) -> tuple[dict, list[str]]:
    """ブラウザから返ってきた書き置きを確かめ、(使える値, 使えなかった項目) を返す。

    書き置きは端末の中にあって、こわれていることも、範囲が変わったあとの
    古い値のこともある。範囲の外の値は使わずに、呼び出し側で知らせる。
    """
    if not isinstance(raw, dict):
        return {}, [f"書き置き全体（{raw!r}）"]

    def is_number(value) -> bool:
        return (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and math.isfinite(value)
        )

    good, bad = {}, []
    for name, (low, high) in REMEMBERED_RANGES.items():
        if name not in raw:
            continue
        entry = raw[name]
        if (
            isinstance(entry, dict)
            and is_number(entry.get("value"))
            and is_number(entry.get("at"))
            and low <= entry["value"] <= high
        ):
            good[name] = {
                "value": float(entry["value"]),
                "at": float(entry["at"]),
                "day": str(entry.get("day", "")),
            }
        else:
            bad.append(f"{name}（{entry!r}）")
    return good, bad


def merge_newer(base: dict, incoming: dict) -> dict:
    """項目ごとに、入れた時刻（at）が新しいほうを残した辞書を返す。"""
    return {
        name: max(
            (source[name] for source in (base, incoming) if name in source),
            key=lambda entry: entry["at"],
        )
        for name in {**base, **incoming}
    }


def sync_with_browser() -> dict:
    """ブラウザの書き置きと突き合わせ、覚えている値を返す。画面の上で1回だけ呼ぶ。

    返す形： {"leaves": {"value": 20.0, "day": "12/11", "at": …}, …}
    まだ一度も入れていない項目は入っていない。
    """
    state = st.session_state
    if "memory_token" not in state:
        state["memory_token"] = uuid.uuid4().hex
        state["memory_values"] = {}     # いま覚えている値
        state["memory_dirty"] = {}      # この画面で打ち替えた（書き置かせる）値
        state["memory_loaded"] = False  # ブラウザから答えが来たか
        state["memory_problem"] = ""

    mount = st.components.v2.component(COMPONENT_KEY, js=_JS)
    result = mount(
        key=COMPONENT_KEY,
        data={
            "token": state["memory_token"],
            "ask": not state["memory_loaded"],
            "write": state["memory_dirty"] or None,
        },
        height=1,
        on_loaded_change=lambda: None,
    )

    answer = result.loaded
    if (
        not state["memory_loaded"]
        and answer
        and answer.get("token") == state["memory_token"]
    ):
        state["memory_loaded"] = True
        if "error" in answer:
            state["memory_problem"] = (
                "この端末では、葉の枚数・葉1枚の面積を覚えておけない"
                f"（プライベートモードなど。{answer['error']}）。"
            )
        else:
            good, bad = parse_remembered(answer.get("values"))
            state["memory_values"] = merge_newer(state["memory_values"], good)
            if bad:
                state["memory_problem"] = (
                    "端末に残っていた値が範囲の外だったので使っていない："
                    + "、".join(bad)
                )
    return state["memory_values"]


def remember_input(name: str, widget_key: str, day_label: str) -> None:
    """入力欄が打ち替えられたときに呼ぶ（number_input の on_change に渡す）。"""
    if name not in REMEMBERED_RANGES:
        raise KeyError(f"覚える項目に {name!r} は入っていない（{list(REMEMBERED_RANGES)}）")
    state = st.session_state
    entry = {
        "value": float(state[widget_key]),
        "day": day_label,
        "at": time.time() * 1000.0,  # 入れた時刻 [ミリ秒]。新しいほうを残すのに使う
    }
    state["memory_values"] = {**state["memory_values"], name: entry}
    state["memory_dirty"] = {**state["memory_dirty"], name: entry}


def catch_missed_edit(
    name: str, widget_key: str, shown: float, expected: float, day_label: str,
) -> None:
    """欄の値が、覚えている値と違っていたら覚え直す。number_input の直後に呼ぶ。

    【いつ起きるのか】
    画面を開いたまま通信が切れ、つなぎ直した直後に値を打ち替えたとき。
    サーバー側は新しい会話として始まるので、on_change（remember_input）が
    呼ばれず、打ち替えた値が書き置かれないまま次に開くと元に戻ってしまう。

    ★ブラウザの書き置きを読み終えるまでは何もしない。読む前は「違う」のが
      当たり前で、古い値で書き置きを上書きしてしまうため。
    """
    if not st.session_state["memory_loaded"] or shown == expected:
        return
    remember_input(name, widget_key, day_label)
    st.rerun()


def key_and_value(
    name: str, first_key: str, remembered: dict | None, default: float,
) -> tuple[str, float]:
    """number_input に渡す (key, value) を返す。

    覚えている値が無いあいだは、呼び出し側の key と既定値のまま。
    覚えている値ができたら別の key に切りかえる。key が変わると Streamlit は
    新しい欄として作り直すので、覚えている値が最初から入る。

    【なぜ session_state に値を書き込む方法にしないのか】（2026-12-11）
    その方法では、ブラウザの返事で計算が途中からやり直しになったとき、
    欄の表示だけが最小値（8.0 枚）になり、計算に使う値と食い違った。
    """
    if remembered is None:
        return first_key, default
    return f"{name}_remembered", remembered["value"]
