"""中央ハウスの実測5分値から、気温・湿度・CO₂ の推定式（core/advisor.py）を当てはめ直す。

【何のためにあるか】
潅水アプリは、日付と日射だけから、その日の気温・水蒸気圧・CO₂ を推定する。
作が進んで記録が増えたら、この道具で係数を出し直して core/advisor.py に写す。

【★守ること（2026-12-25 ユーザー指示）】
帳尻を合わせる計算をしない。係数は「気温なら気温の実測」「CO₂ ならCO₂の実測」に
合わせて決め、式の形も、その入力自身の外れだけで選ぶ。
蒸散量が合うように係数を選んではいけない（この道具は蒸散量を計算しない）。

【式の形】θ ＝ 2π × 通日 ÷ 365.25、明るさ ＝ その日の日射 − 平年の日射
  日中の気温・水蒸気圧・相対湿度
      季節の曲線 ＋（傾き ＋ 冬の傾き × cosθ）× 明るさ
  日中のCO₂
      季節の曲線 ＋ A × exp(−日射/4) ＋ 今作のずれ（一定の分 ＋ 暗い日の分 × exp(−日射/4)）
  夜の気温・水蒸気圧
      季節の曲線
  夜のCO₂
      季節の曲線 ＋ 今作のずれ

【使い方】（このフォルダの1つ上で、PowerShell から）
    py "tools/気温湿度CO2を当てはめ直す.py" "4週記録CSVのフォルダ" 2026-09-01
  2つ目は「今作」の始まりの日。これ以後の記録を今作として扱う。
"""

from __future__ import annotations

import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from core.advisor import normal_radiation_mj          # noqa: E402
from core.loader import load_and_prepare              # noqa: E402
from core.solar import solar_day                      # noqa: E402

HOUSE = "中央"                 # 湿球があるのは中央だけ
POINTS_PER_DAY = 288           # 5分 × 24時間
CO2_SCALE_MJ = 4.0             # core.advisor.CO2_RADIATION_RESPONSE と同じ
BLOCK_DAYS = 14                # 当たりを確かめるとき、続けて抜く日数
INPUT_COLUMNS = ["dry_bulb_c", "vapor_pressure_kpa", "co2_ppm", "solar_w_per_m2"]

#: 項目 → 式の形の候補。最初が前の形。
CANDIDATES = {
    "temp_c": ("明るさ", "明るさ+冬の傾き"),
    "ea_kpa": ("明るさ", "明るさ+冬の傾き"),
    "rh": ("明るさ", "明るさ+冬の傾き"),
    "co2_ppm": ("暗さ", "暗さ+今作", "暗さ+今作+今作の暗さ"),
    "night_temp_c": ("季節", "季節+今作"),
    "night_ea_kpa": ("季節", "季節+今作"),
    "night_co2_ppm": ("季節", "季節+今作"),
}


def available_months(folder: Path) -> list[str]:
    """フォルダにある中央のCSVの月（"202611" など）を古い順に返す。"""
    months = sorted(p.stem[-6:] for p in folder.glob(f"4週記録{HOUSE}_*.csv"))
    if not months:
        raise FileNotFoundError(f"4週記録{HOUSE}_*.csv が見つからない: {folder}")
    return months


def daily_means(folder: Path, months: list[str]) -> pd.DataFrame:
    """1日ごとに、日の出〜日没とそれ以外の平均を出す。欠けのある日は除く。"""
    rows = []
    for month in months:
        frame, _ = load_and_prepare(folder, HOUSE, [month])
        for date, day in frame.groupby(frame["timestamp"].dt.date):
            complete = (len(day) == POINTS_PER_DAY
                        and not day[INPUT_COLUMNS].isna().any().any())
            if not complete or not bool(day["wet_bulb_reliable"].iloc[0]):
                continue
            sun = solar_day(date.timetuple().tm_yday)
            stamp = day["timestamp"].dt
            hour = stamp.hour + stamp.minute / 60.0 + 2.5 / 60.0
            light = (hour >= sun.sunrise_h) & (hour < sun.sunset_h)
            rows.append({
                "date": date,
                "mj": float(day["solar_w_per_m2"].sum() * 300.0 / 1e6),
                "temp_c": day.loc[light, "dry_bulb_c"].mean(),
                "ea_kpa": day.loc[light, "vapor_pressure_kpa"].mean(),
                "rh": day.loc[light, "relative_humidity"].mean(),
                "co2_ppm": day.loc[light, "co2_ppm"].mean(),
                "night_temp_c": day.loc[~light, "dry_bulb_c"].mean(),
                "night_ea_kpa": day.loc[~light, "vapor_pressure_kpa"].mean(),
                "night_co2_ppm": day.loc[~light, "co2_ppm"].mean(),
            })
    return pd.DataFrame(rows)


def design_columns(days: pd.DataFrame, this_season_from: dt.date) -> dict[str, np.ndarray]:
    """当てはめに使う列を名前つきで並べる。"""
    doy = np.array([d.timetuple().tm_yday for d in days["date"]])
    theta = 2.0 * np.pi * doy / 365.25
    mj = days["mj"].to_numpy(float)
    bright = mj - np.array([normal_radiation_mj(int(j)) for j in doy])
    dark = np.exp(-mj / CO2_SCALE_MJ)
    season = np.array([d >= this_season_from for d in days["date"]], dtype=float)
    return {
        "定数": np.ones(len(days)), "sin1": np.sin(theta), "cos1": np.cos(theta),
        "sin2": np.sin(2 * theta), "cos2": np.cos(2 * theta),
        "明るさ": bright, "冬の傾き": bright * np.cos(theta),
        "暗さ": dark, "今作": season, "今作の暗さ": season * dark,
    }


def matrix(columns: dict[str, np.ndarray], form: str) -> tuple[list[str], np.ndarray]:
    names = ["定数", "sin1", "cos1", "sin2", "cos2"]
    names += [n for n in form.split("+") if n != "季節"]
    return names, np.column_stack([columns[n] for n in names])


def held_out_errors(x: np.ndarray, y: np.ndarray, blocks: np.ndarray) -> np.ndarray:
    """2週間ずつ抜いて当てはめ、抜いた日を予測した外れ（実測 − 予測）を返す。"""
    predicted = np.empty(len(y))
    for block in np.unique(blocks):
        out = blocks == block
        coef, *_ = np.linalg.lstsq(x[~out], y[~out], rcond=None)
        predicted[out] = x[out] @ coef
    return y - predicted


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.mean(values ** 2)))


def main(folder: Path, this_season_from: dt.date) -> None:
    days = daily_means(folder, available_months(folder))
    columns = design_columns(days, this_season_from)
    first = min(days["date"])
    blocks = np.array([(d - first).days // BLOCK_DAYS for d in days["date"]])
    winter = np.array([d.month in (11, 12, 1, 2) for d in days["date"]])
    season = columns["今作"] > 0
    print(f"{len(days)}日（{first}〜{max(days['date'])}、うち今作 {int(season.sum())}日）")
    print("外れは、2週間ずつ抜いて予測したときの 実測 − 予測 の大きさ\n")
    for item, forms in CANDIDATES.items():
        y = days[item].to_numpy(float)
        print(item)
        for form in forms:
            names, x = matrix(columns, form)
            error = held_out_errors(x, y, blocks)
            coef, *_ = np.linalg.lstsq(x, y, rcond=None)
            print(f"  {form}: 外れ 全部 {rms(error):.4g} ／ 11〜2月 {rms(error[winter]):.4g}"
                  f" ／ 今作の11〜2月 {rms(error[winter & season]):.4g}")
            print("     " + "  ".join(f"{n} {c:.5f}" for n, c in zip(names, coef)))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    if len(sys.argv) != 3:
        raise SystemExit("使い方: py この道具 4週記録CSVのフォルダ 今作の始まりの日(YYYY-MM-DD)")
    main(Path(sys.argv[1]), dt.date.fromisoformat(sys.argv[2]))
