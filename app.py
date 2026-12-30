"""
今日の潅水量のめやす — ブラウザで動く画面。

【起動のしかた】
このフォルダで、コマンドプロンプト（または PowerShell）から

    py -m streamlit run app.py

と打つ。ブラウザが自動で開く。閉じるときは黒い画面で Ctrl+C。

【この画面の役割】
朝、日射予測と葉の枚数を入れると、潅水量のめやすが出る。
いちばん大事なのは **「10MJあたり潅水量」** で、これを
液肥混入機レシピのアプリにそのまま入れれば、潅水時間が決まる。

【画面の作り】
スマホでも使えるよう、サイドバーは使わず本体に縦に並べている。
上から順に「よく触るもの → ときどき触るもの → 結果 → 参考」。
日付・ハウス・空のすぐ下に、計算のたびに触る5つ（全天日射量・葉の枚数・
葉1枚の面積・気温・湿度）をたたまずに並べている（2026-11-07）。
上乗せ・CO₂ と細かい設定は折りたたみの中にしまってある。

【計算の立ち位置】
潅水量は物理式から出している（エネルギー収支・気孔コンダクタンス・
Beer則・Campbell 式9.20/9.22）。過去の潅水記録はモデルには使っておらず、
答え合わせのために画面に並べているだけ。
"""

from __future__ import annotations

import datetime as dt
from urllib.parse import urlencode

import streamlit as st

from browser_memory import (
    catch_missed_edit,
    key_and_value,
    remember_input,
    sync_with_browser,
)
from config import (
    CLOUDY_TAU,
    COVER_TRANSMITTANCE,
    DRIP_WETTED_FRACTION,
    HOUSE_SPECS,
    FEED_EC_BAND_BY_MONTH,
    FEED_EC_CONCENTRATION_FACTOR_ASSUMED,
    FERTILIZER_EC_DS_PER_M_PER_G_PER_L,
    FERTILIZER_N_EFFICIENCY,
    FERTILIZER_N_FRACTION_DEFAULT,
    FIELD_CAPACITY_POTENTIAL_J_PER_KG,
    LEACHING_FRACTION,
    LEAF_AREA_PER_LEAF_M2,
    OPERATED_FEED_EC_BY_MONTH,
    RAW_WATER_EC_DS_PER_M,
    RECIPE_RADIATION_COEF,
    ROOT_SYSTEM_MAX_UPTAKE_MM_PER_DAY,
    ROOT_ZONE_DEPTH_M,
    SALINITY_YIELD_THRESHOLD_ECE,
    SOIL_N_SUPPLY_KG_PER_10A,
    SOLAR_SITE,
    STOMATA_SCALE_FACTOR,
    TARGET_FRESH_YIELD_KG_PER_M2,
    WIND_SPEED_M_PER_S,
)

from core.advisor import (
    CO2_DEPARTURE_THIS_SEASON,
    MONTHS_WITH_WEAK_DATA,
    advise,
    co2_departure_for_date,
    forecast_from_date,
    normal_radiation_mj,
)
from core.canopy import leaf_count_per_m2
from core.irrigation_history import describe_source, lookup
from core.nitrogen import advise_fertilizer_n, advise_fertilizer_n_week
from core.psychrometry import saturation_vapor_pressure_kpa
from core.salinity import (
    clamp_daily_n_to_ec_band,
    daily_n_for_reduced_irrigation,
    daily_n_from_feed_ec,
    osmotic_potential_j_per_kg,
    salinity_response,
    soil_solution_to_saturated_extract,
    steady_state_concentration_factor,
    uptake_driving_force_ratio,
)
from core.soil import (
    FIELD_CAPACITY_WATER_CONTENT,
    WILTING_POINT_WATER_CONTENT,
    describe_soil_state,
    pf_from_potential,
    potential_from_pf,
    water_content_from_potential,
)
from core.solar import (
    clear_sky_tau,
    cover_transmittance_for_date,
    sensor_basis_radiation_mj,
    solar_day_from_date,
)
from core.water_balance import WaterBalanceSettings, steady_state

st.set_page_config(page_title="今日の潅水量のめやす", page_icon="💧", layout="wide")

#: 1アールは100m²。10アール＝1000m²。
M2_PER_10A = 1000.0

#: 1週間のN量を見るときの日数。レシピ側が nweek を 7 で割るので 7 に揃える。
WEEK_DAYS = 7

#: 日本時間（世界標準時より9時間進んでいる）。
#: 【なぜ要るのか】（2026-12-11）
#: 公開先のサーバーの時計は世界標準時なので、dt.date.today() のままだと
#: 日本の 0:00〜8:59 に開いたとき、日付が前の日になってしまう。
JST = dt.timezone(dt.timedelta(hours=9))

#: 液肥混入機レシピアプリの場所。朝の数字をここへ渡す。
RECIPE_APP_URL = "https://happy-tomato-farm.github.io/ekihi/"

#: ハウスごとの潅水の割合 [%] の選択肢（2026-11-07 ユーザー指定）。
#: スマホで押すだけで選べるよう、5%刻みのボタンにする（打ち間違いが起きない）。
HOUSE_PERCENT_CHOICES = (100, 95, 90, 85, 80)

#: レシピへ渡す表の、日射の格子 [MJ/m²]（ハウスセンサー基準）。
#:
#: 【なぜ暗い側だけ1MJ刻みなのか】
#: 表の点のあいだは直線で結ぶ。蒸散の曲がりは暗い側で急なので、
#: 2MJ刻みにすると補間のずれが 2.3% まで出る。1MJ刻みなら 0.8% に収まる。
#: 明るい側は 2MJ刻みでも 0.36% しかずれない。
RADIATION_GRID_MJ = (
    0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0,
    12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0, 26.0,
)


@st.cache_data(show_spinner="液肥レシピへ渡す表を作っている…")
def transpiration_curve(
    date: dt.date, lai: float, wind_speed_m_per_s: float,
) -> tuple[float, ...]:
    """日射の格子ごとの予測蒸散量 [L/m²] を並べて返す。

    【何のために要るのか】
    液肥混入機レシピは「潅水量 ＝ 10MJあたり潅水量 × 実質日射 ÷ 10」という
    直線で水を出している。ところがモデルの蒸散は日射に対して直線ではない。
    朝に快晴で決めた係数のまま日射だけ下がると、1日の合計がずれる。

        実際の日射   直線で出る水   正しい水    ずれ
          2 MJ         0.541        0.666    −18.8%
          6 MJ         1.623        1.508     +7.7%
         12 MJ（計画）  3.246        3.243     +0.1%
         16 MJ         4.328        4.577     −5.4%

    暗い日に直線が多めに出るのは、夜の蒸散と塩を流す上乗せが
    日射に比例して減らないため。この表を渡せば、レシピ側でも
    曲がりを保ったまま1日の合計を出せる。

    【気温・湿度・CO₂ は推定値を使う。手で打ち替えた値は使わない】
    表が答えるのは「もしこの日が 2MJ だったら」という問いなので、
    12MJ を前提に打ち込んだ気温をそのまま当てるのは筋が違う。

    【上乗せ率は掛けていない】
    純粋な蒸散量を返す。上乗せはただの倍率なので、掛けるのはレシピ側でよい。
    表の次元を増やさずに済む。

    ★この関数は17回 advise() を呼ぶので 3〜4秒かかる。
      日付・LAI・風速が変わらなければ計算し直さないよう
      st.cache_data で覚えさせている。
    """
    return tuple(
        advise(
            forecast_from_date(mj, date),
            lai=lai,
            wind_speed_m_per_s=wind_speed_m_per_s,
        ).transpiration_l_per_m2
        for mj in RADIATION_GRID_MJ
    )


#: 「潅水基準を変えたらどうなるか」の表で振る L/10MJ の値。
IRRIGATION_BASIS_GRID = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)


@st.cache_data(show_spinner="潅水基準ごとの落ち着き先を計算している…")
def irrigation_basis_outcomes(
    effective_radiation_mj: float,
    potential_transpiration_mm: float,
    root_zone_depth_m: float,
    wetted_fraction: float,
    max_uptake_mm_per_day: float,
    start_water_content: float,
) -> tuple[dict, ...]:
    """潅水基準ごとの「落ち着き先」を並べて返す。

    【何をしているか】
    L/10MJ を 1.0〜4.0 で振り、同じ天気が毎日つづいたときに
    流亡率・pF・空気率がどこに落ち着くかを steady_state で求める。

    ★計算の中身は変えていない。**呼び出しを覚えさせているだけ**。
      steady_state を7回呼ぶので 2.7秒かかり、しかもこれまでは
      日付やハウスを変えるたびに毎回走っていた（2026-10-07 に計測）。
      入力が同じなら同じ答えになる純粋な計算なので、st.cache_data で覚えてよい。

    【なぜ settings をばらして受け取るのか】
    st.cache_data は引数で結果を見分ける。dataclass をそのまま渡すより、
    中身の数値で受けたほうが取り違えが起きない（transpiration_curve と同じ作法）。

    Returns:
        表の1行ぶんの dict を並べたもの。`落ち着いたか` は後段の警告で使う。
    """
    settings = WaterBalanceSettings(
        root_zone_depth_m=root_zone_depth_m,
        wetted_fraction=wetted_fraction,
        max_uptake_mm_per_day=max_uptake_mm_per_day,
    )
    outcomes = []
    for basis in IRRIGATION_BASIS_GRID:
        irrigation = basis * effective_radiation_mj / 10.0
        steady = steady_state(
            irrigation_mm=irrigation,
            potential_transpiration_mm=potential_transpiration_mm,
            settings=settings,
            initial_water_content=start_water_content,
        )
        balance = steady.balance
        outcomes.append({
            "潅水基準 [L/10MJ]": basis,
            "1日の潅水 [L/m²]": round(irrigation, 2),
            "蒸散 [L/m²]": round(balance.actual_transpiration_mm, 2),
            "潅水/蒸散": round(
                irrigation / balance.actual_transpiration_mm, 2
            ) if balance.actual_transpiration_mm > 0 else None,
            "流亡率 [%]": round(balance.drainage_fraction * 100),
            "夕方 pF": round(balance.end_pf, 2),
            "最小空気率 [%]": round(balance.min_air_filled_porosity * 100, 1),
            # 落ち着かない行は「—」を入れるので、列全体を文字列にそろえる
            # （数値と文字列が混ざると表の変換で警告が出る）
            "落ち着くまで [日]": f"{steady.days}" if steady.settled else "—",
            "落ち着いたか": steady.settled,
        })
    return tuple(outcomes)


def panel(title: str, body: str, accent: str, background: str) -> None:
    """色のついた四角で囲んで表示する。

    st.info などより目立たせたい、結果の要点だけに使う。
    Streamlit の素の部品では枠の色を変えられないので HTML を書いている。
    """
    st.markdown(
        f"""
        <div style="
            border-left: 6px solid {accent};
            background: {background};
            border-radius: 6px;
            padding: 0.9rem 1.1rem;
            margin-bottom: 0.8rem;
        ">
          <div style="
              font-weight: 700; font-size: 1.0rem;
              color: {accent}; margin-bottom: 0.45rem;
          ">{title}</div>
          <div style="font-size: 0.95rem; line-height: 1.7;">{body}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def recipe_button_html(
    link: str, note: str = "",
    houses_line: str = "中央・東の両方にこの数字が入る",
) -> str:
    """液肥混入機レシピへ飛ぶ、黄色く目立つボタンの HTML を返す。

    【なぜ st.link_button を使わないのか】
    あちらは色を変えられない。朝いちばんに押す出口なので、
    ほかの部品に埋もれないよう色で区別する（panel と同じ理由で HTML を書く）。

    【スマホ前提の作り】
    - 幅いっぱい・高さ大きめ（指で押しやすい的にする）
    - 文字は折り返して読める大きさに保つ
    - 別タブで開く。めやすの画面を閉じずに行き来できる

    Args:
        link: 飛び先の URL（数字を載せたもの）
        note: ボタンの下に小さく添える一行（渡す数字など）。空なら出さない
        houses_line: ボタンの2行目。どのハウスに何％で入るか
    """
    under = (
        f'<div style="font-size:0.78rem; color:#5b5b5b; margin:0.25rem 0 0.9rem 0;'
        f' text-align:center;">{note}</div>'
        if note else '<div style="margin-bottom:0.9rem;"></div>'
    )
    return f"""
    <a href="{link}" target="_blank" rel="noopener" style="
        display:block; width:100%; box-sizing:border-box;
        background:#ffc733; color:#3d2f00;
        border:2px solid #d9a400; border-radius:10px;
        padding:0.95rem 0.8rem; text-align:center;
        font-weight:800; font-size:1.02rem; line-height:1.4;
        text-decoration:none;
        box-shadow:0 2px 4px rgba(0,0,0,0.15);
    ">🧪 液肥混入機レシピを開く<br>
      <span style="font-size:0.82rem; font-weight:600;">
        {houses_line}
      </span>
    </a>
    {under}
    """


# =============================================================================
# 1. よく触る入力（最上部）
# =============================================================================

st.title("💧 今日の潅水量のめやす")

# 前に入れた「葉の枚数」「葉1枚の面積」を、この端末（ブラウザ）から読む。
# 覚えるのはこの2つだけ（2026-12-11 ユーザー指定）。
remembered_inputs = sync_with_browser()
if st.session_state["memory_problem"]:
    st.warning(st.session_state["memory_problem"])

# --- 液肥混入機レシピへのボタン（画面の一番上）---
#
# ★中身はまだ作れない。リンクに載せる数字（潅水量・N量）が決まるのは
#   第7節なので、ここでは**場所だけ**取っておき、あとから流し込む。
#   st.empty() は「あとで書き換えられる空き地」を作る部品。
#   日付やハウスを変えると画面全体が描き直されるので、中身も入れ直される。
recipe_button_top = st.empty()

# --- ハウスごとの潅水の割合（2026-11-07 ユーザー指定）---
#
# 計算した潅水量を、ハウスによっては 90% などに減らしてレシピへ送る。
# 水は割合どおりに減らし、N量はECの帯に収まる限りそのまま（倍率を下げる）。
# 帯の上限に当たったら、倍率はそこで止める（第7-2節）。
#
# ★既定はどちらも 100%。100% のハウスには何も足さないので、
#   触らなければレシピへのリンクは今までと同じ。
# ★ボタンの列（segmented_control）にしたのは、スマホで押すだけで選べて、
#   画面を縦に送る指が触れても値が少しずつ動くことがないため。
#   required=True で、押し直しても「何も選んでいない」状態にはならない。
st.caption("液肥レシピへ送る潅水の割合（ハウスごと）")
house_percent = {}
percent_columns = st.columns(len(HOUSE_SPECS))
for column, name in zip(percent_columns, HOUSE_SPECS):
    with column:
        chosen = st.segmented_control(
            f"{name}の潅水",
            options=HOUSE_PERCENT_CHOICES,
            default=100,
            required=True,
            format_func=lambda value: f"{value}%",
            key=f"house_percent_{name}",
            width="stretch",
        )
    if chosen not in HOUSE_PERCENT_CHOICES:
        raise ValueError(
            f"{name}の潅水の割合が {chosen!r} になっている。"
            f"選べるのは {HOUSE_PERCENT_CHOICES} のどれか。"
        )
    house_percent[name] = chosen

today = dt.datetime.now(JST).date()
today_label = f"{today.month}/{today.day}"

row = st.columns([1.2, 1, 1.4])
with row[0]:
    target_date = st.date_input("① 日付", today)
with row[1]:
    house = st.selectbox("ハウス", list(HOUSE_SPECS.keys()))
with row[2]:
    preset = st.radio(
        "きょうの空",
        ["快晴", "平年なみ", "曇天", "自分で入れる"],
        index=0,
        horizontal=True,
        help=(
            "快晴・曇天は太陽の位置から計算した値。"
            "平年なみは実測の同じ日付の平均。"
            "気象予報の日射量があるなら「自分で入れる」が一番当たる。"
        ),
    )

month = target_date.month
day_of_year = target_date.timetuple().tm_yday
planned_leaves = leaf_count_per_m2(target_date)

# --- 詳しい設定はたたんでおく ---
#
# 【なぜスライダーをやめたか】（2026-09-25）
# スマホで画面を上下にスワイプすると、指が触れたスライダーが動いてしまう。
# 気づかないうちに値が変わって、出てくる水の量がずれる。
# 数値入力欄なら、タップして数字を打つまで動かない。
#
# 【なぜタブをやめて expander にしたか】
# タブは「常にどれか1つが開いている」ので、触るつもりのない設定が
# いつも画面に出ている。expander なら閉じておける＝誤って触らない。
#
# ★ここで決めた値が下の日射計算に要るので、位置は画面の上のまま。
#   閉じていれば場所は取らない。

with st.expander("☀ 日射の細かい設定", expanded=False):
    st.caption("ふだんは触らなくてよい。空がふつうでない日だけ τ を動かす。")

    st.markdown("**物理の設定（外の日射 → ハウス内センサー値）**")
    cols = st.columns(2)
    with cols[0]:
        tau = st.number_input(
            "大気透過率 τ", min_value=0.20, max_value=0.95,
            value=float(clear_sky_tau(day_of_year)), step=0.01, format="%.2f",
            key=f"tau_{target_date}",
            help=(
                "空の澄み具合。0.20〜0.95 の範囲。"
                "初期値は日付から決まる快晴値で、"
                "宇都宮気象台の実測341日から当てはめた。"
                "黄砂・花粉・煙霧の日は 0.05〜0.15 下げる。"
            ),
        )
    with cols[1]:
        transmittance_base = st.number_input(
            "ハウス被覆の透過率（年の水準）", min_value=0.50, max_value=0.90,
            value=float(COVER_TRANSMITTANCE), step=0.005, format="%.3f",
            help=(
                "0.50〜0.90 の範囲。フィルムの齢で決まる水準。"
                "実測では 2019年 0.76 → 2026年 0.67。"
                "★2026年6月に張り替えた後のデータはまだ無いので、"
                "快晴の日が10日ほどたまったら測り直すこと。"
                "季節の変化は下に書いたとおり自動で掛かる。"
            ),
        )
    transmittance_today = cover_transmittance_for_date(
        day_of_year, transmittance_base
    )
    st.caption(
        f"この日の快晴 τ は **{clear_sky_tau(day_of_year):.3f}**"
        f"（1月 0.87 ／ 7月 0.57）。曇天なら 0.45 あたり。　／　"
        f"この日の透過率は **{transmittance_today:.3f}**"
        f"（水準 {transmittance_base:.3f} × 季節 "
        f"{transmittance_today / transmittance_base:.3f}）。"
        f"5月中旬が最大、11月中旬が最小で 1.13 倍の幅がある。"
    )

    st.divider()
    st.markdown("**液肥混入機レシピと合わせる係数（物理量ではない）**")
    cols2 = st.columns(2)
    with cols2[0]:
        recipe_coef = st.number_input(
            "レシピの日射センサー係数", min_value=0.50, max_value=0.90,
            value=float(RECIPE_RADIATION_COEF), step=0.01, format="%.2f",
            help=(
                "0.50〜0.90 の範囲。「実質日射」＝ センサー値 ÷ この係数。"
                "作業日誌の「センサー補正係数 6.5」に対応する。"
                "★実測の透過率に合わせる必要はない。"
                "レシピ側と同じ値であることだけが大事。"
            ),
        )
    with cols2[1]:
        film_factor = st.number_input(
            "フィルム劣化係数", min_value=0.70, max_value=1.00,
            value=float(HOUSE_SPECS[house]["film_degradation_factor"]),
            step=0.01, format="%.2f",
            help=(
                "0.70〜1.00 の範囲。これもレシピ側の film と同じ値にすること。"
                "ずれると、実際に出る水の量がその比率でずれる。"
            ),
        )
    st.caption(
        f"液肥混入機レシピの「{house}」の設定は "
        f"film = {HOUSE_SPECS[house]['film_degradation_factor']:.2f}、"
        f"日射センサーの係数 = {RECIPE_RADIATION_COEF * 10:.1f}。"
        f"　この2つは単位の取り決めなので、分子（潅水量）と分母（実質日射）で"
        f"打ち消し合う。実測に合っていなくてよい。"
    )

    st.divider()
    st.markdown("**日射をどちらの基準で入れるか**")
    # 既定は「気象予報の全天日射量」。毎朝見るのは天気予報の数字であって、
    # ハウス内センサーの値は事前には分からないため。
    radiation_basis = st.radio(
        "日射をどちらの基準で入れるか",
        ["気象予報の全天日射量", "ハウスの中（センサー値）"],
        label_visibility="collapsed",
        help=(
            "ハウスのセンサーは屋根の下にあるので、外より小さい値が出る。"
            "ふだんは気象庁やウェザーニュースの予報値をそのまま入れればよい。"
            "ハウス内の実測値を入れたいときだけ下を選ぶ。"
            "選ぶと、入力欄の単位と「この日の目安」の基準が切り替わる。"
        ),
    )
    inside_basis = radiation_basis.startswith("ハウスの中")

with st.expander("🪴 土と群落の設定", expanded=False):
    st.caption("土と群落の前提。実測できていない値が多いので、感度を見るのに使う。")
    cols = st.columns(2)
    with cols[0]:
        wind = st.number_input(
            "群落内の風速 [m/s]", min_value=0.1, max_value=3.0,
            value=float(WIND_SPEED_M_PER_S), step=0.1, format="%.1f",
            help=(
                "0.1〜3.0 の範囲。ダクト送風を24時間しているので 0.2 を既定にしている。"
                "サイドカーテンを開けると上がるが、0.2→2.0 でも蒸散は1.21倍止まり。"
            ),
        )
        root_depth = st.number_input(
            "根群域の深さ [m]", min_value=0.20, max_value=0.80,
            value=float(ROOT_ZONE_DEPTH_M), step=0.05, format="%.2f",
            help="0.20〜0.80 の範囲。実測できていないが、水の配分にはほとんど効かない。",
        )
        start_pf = st.number_input(
            "朝の土壌 pF", min_value=1.2, max_value=3.5,
            value=1.8, step=0.1, format="%.1f",
            help="1.2〜3.5 の範囲。1.8 が圃場容水量。"
                 "前日の潅水が効いていればこのあたり。",
        )
    with cols[1]:
        wetted = st.number_input(
            "点滴で濡れる床面積の割合", min_value=0.3, max_value=1.0,
            value=float(DRIP_WETTED_FRACTION), step=0.05, format="%.2f",
            help="0.3〜1.0 の範囲。",
        )
        max_uptake = st.number_input(
            "根系の最大吸水速度 [mm/日]", min_value=3.0, max_value=12.0,
            value=float(ROOT_SYSTEM_MAX_UPTAKE_MM_PER_DAY), step=0.5, format="%.1f",
            help="3.0〜12.0 の範囲。",
        )
    st.caption(
        f"気孔コンダクタンス倍率は {STOMATA_SCALE_FACTOR}（文献に合わせた値）で固定。"
    )

# --- 日射の3つの目安 ---
# 外の日射 → センサー値 は、その日の透過率（季節変化つき）だけで換算する。
# 以前あった較正係数 1.20 は廃止した（config.py 第4-3節）。
outside_to_sensor = transmittance_today
normal_mj = normal_radiation_mj(day_of_year)
clear_mj = sensor_basis_radiation_mj(
    target_date, tau=tau, cover_transmittance=transmittance_base,
)
cloudy_mj = sensor_basis_radiation_mj(
    target_date, tau=CLOUDY_TAU, cover_transmittance=transmittance_base,
)
preset_values = {"快晴": clear_mj, "平年なみ": normal_mj, "曇天": cloudy_mj}
default_inside = preset_values.get(preset, clear_mj)

# =============================================================================
# 1-2. 毎朝触るところ（たたまずに出しておく）
# =============================================================================
#
# 【よく触る5つを、たたまずに並べる】（2026-11-07 ユーザー指定）
# 全天日射量・葉の枚数・葉1枚の面積・気温・湿度は計算のたびに触るので、
# 折りたたみから出してここに並べる。上乗せとCO₂はふだん触らないので、
# 下の折りたたみに残す。
#
# ★置き場所を変えただけ。入力欄の中身（範囲・初期値・key）と、
#   値が決まる順番（日射 → 葉 → 推定の気温・湿度 → 打ち替え）は変えていない。
#   （葉の2つは 2026-12-11 から、前に入れた値を端末が覚える。browser_memory.py）
#   スマホの幅では st.columns が縦1列に積まれる。

st.divider()

# --- 日射の入力 ---
# 基準の選び分けは「日射の細かい設定」の中に移してある。
# ふだんは気象予報の全天日射量をそのまま入れるので、画面に出す必要がない。
bottom = st.columns([1.4, 1])
with bottom[0]:
    if inside_basis:
        entered = st.number_input(
            "ハウス内の日射 [MJ/m²]",
            min_value=0.0, max_value=30.0,
            value=float(round(default_inside, 1)), step=0.5,
            key=f"rad_in_{target_date}_{preset}",
            help="液肥混入機レシピのアプリに入れるのと同じ値。",
        )
        radiation = entered
    else:
        entered = st.number_input(
            "気象予報の全天日射量 [MJ/m²]",
            min_value=0.0, max_value=45.0,
            value=float(round(default_inside / outside_to_sensor, 1)), step=0.5,
            key=f"rad_out_{target_date}_{preset}",
            help="気象庁やウェザーニュースなどの全天日射量の予報値。",
        )
        radiation = entered * outside_to_sensor
with bottom[1]:
    # 目安は入力欄と同じ基準で出す。基準が違うものを並べると読み違える。
    # 全天基準にするときは、ハウス内の値をその日の透過率で割り戻す。
    scale = 1.0 if inside_basis else 1.0 / outside_to_sensor
    basis_label = "ハウス内" if inside_basis else "全天（ハウスの外）"
    st.caption(
        f"この日の目安（{basis_label}）\n\n"
        f"快晴 **{clear_mj * scale:.1f}** ／ 平年 **{normal_mj * scale:.1f}** ／ "
        f"曇天 **{cloudy_mj * scale:.1f}** MJ/m²"
    )

# --- 葉（作業計画の週ごとの目標が初期値。実際と違うときに打ち替える）---
leaf_row = st.columns(2)
with leaf_row[0]:
    st.markdown("**② 葉の枚数 [枚/m²]**")
    # 一度でも打ち替えたら、次に開いたときも（日付を変えても）その値を使う。
    # まだ一度も打ち替えていない端末では、作業計画の値が入る。
    remembered_leaves = remembered_inputs.get("leaves")
    leaves_key, leaves_value = key_and_value(
        "leaves", f"leaves_{target_date}", remembered_leaves,
        float(round(planned_leaves, 1)))
    leaves_per_m2 = st.number_input(
        "葉の枚数", min_value=8.0, max_value=48.0,
        value=leaves_value, step=0.5, format="%.1f",
        label_visibility="collapsed",
        key=leaves_key,
        on_change=remember_input,
        args=("leaves", leaves_key, today_label),
        help=(
            "8〜48 の範囲。打ち替えた値はこの端末が覚えていて、"
            "次に開いたときも入っている。まだ打ち替えていなければ、"
            "作業計画シート「葉枚数管理／必要枚数/㎡」の週ごとの目標値が入る"
            "（冬16枚→春40枚と倍以上動く）。"
        ),
    )
    catch_missed_edit(
        "leaves", leaves_key, leaves_per_m2, leaves_value, today_label)
    # 打ち替えた値が残るようになったので、作業計画の枚数と見比べられるよう、
    # 欄のすぐ下に、ほかの説明より濃い字で出す（2026-12-11 ユーザー指定）。
    st.markdown(
        f"作業計画の枚数（週{target_date.isocalendar()[1]}）："
        f"**{planned_leaves:.1f} 枚/m²**"
    )
    if remembered_leaves is not None:
        st.caption(f"{remembered_leaves['day']} に入れた値を使っている。")
with leaf_row[1]:
    st.markdown("**③ 葉1枚の面積 [m²]**")
    remembered_area = remembered_inputs.get("leaf_area")
    area_key, area_value = key_and_value(
        "leaf_area", "leaf_area", remembered_area,
        float(LEAF_AREA_PER_LEAF_M2))
    leaf_area = st.number_input(
        "葉1枚の面積", min_value=0.06, max_value=0.22,
        value=area_value, step=0.01, format="%.2f",
        label_visibility="collapsed",
        key=area_key,
        on_change=remember_input,
        args=("leaf_area", area_key, today_label),
        help=(
            "0.06〜0.22 の範囲。★実測してほしい値。結果にいちばん効く。"
            "打ち替えた値はこの端末が覚えていて、次に開いたときも入っている。"
        ),
    )
    catch_missed_edit(
        "leaf_area", area_key, leaf_area, area_value, today_label)
    if remembered_area is not None:
        st.caption(f"{remembered_area['day']} に入れた値を使っている。")
    lai = leaves_per_m2 * leaf_area
    st.caption(f"**LAI = {lai:.2f}**（葉の枚数 × 葉1枚の面積）")
    if lai > 5.0:
        st.caption("⚠ LAI 5 超。葉1枚の面積が過大でないか確かめること。")

# 気温・湿度は日射が決まってから推定するので、ここで計算
auto = forecast_from_date(radiation, target_date)


def remember_first_default(key: str, value):
    """入力欄が最初に作られたときの初期値を覚えておき、それを返す。

    【何のために要るのか】（2026-11-07）
    気温・湿度・CO₂ の欄は key に日付と「きょうの空」しか入っていないので、
    日射を打ち替えても欄は推定し直されず、最初の値のまま残る
    （Streamlit は key が同じなら、初期値の引数が変わっても欄の値を保つ）。
    だから「いまの推定値と違う」では、ユーザーが触ったのか、日射を変えたせいで
    推定とずれただけなのかを見分けられない。
    最初の初期値と比べれば「触ったかどうか」が分かる。

    ★値を覚えるだけで、欄の中身や計算には何も手を入れない。
    """
    if "first_defaults" not in st.session_state:
        st.session_state["first_defaults"] = {}
    remembered = st.session_state["first_defaults"]
    if key not in remembered:
        remembered[key] = value
    return remembered[key]


# --- 気温・湿度（日付と日射から推定した値が初期値）---
temp_key = f"temp_{target_date}_{preset}"
rh_key = f"rh_{target_date}_{preset}"
co2_key = f"co2_{target_date}_{preset}"
temp_default = float(round(auto.mean_temp_c, 1))
rh_default = int(round(auto.mean_relative_humidity * 100))
co2_default = float(round(auto.mean_co2_ppm))
remember_first_default(temp_key, temp_default)
remember_first_default(rh_key, rh_default)
remember_first_default(co2_key, co2_default)
# 欄が作られたときの日射。いまの日射と違えば、欄は推定し直されていない
weather_radiation = remember_first_default(f"radiation_for_{temp_key}", radiation)

weather = st.columns(2)
with weather[0]:
    st.markdown("**④ 日中の平均気温 [℃]**")
    manual_temp = st.number_input(
        "気温", min_value=5.0, max_value=40.0,
        value=temp_default, step=0.5, format="%.1f",
        label_visibility="collapsed",
        key=temp_key,
        help="5〜40 の範囲。",
    )
    st.caption(f"推定値は **{auto.mean_temp_c:.1f} ℃**")
with weather[1]:
    st.markdown("**⑤ 日中の平均湿度 [%]**")
    manual_rh = st.number_input(
        "湿度", min_value=30, max_value=95,
        value=rh_default, step=1,
        label_visibility="collapsed",
        key=rh_key,
        help="30〜95 の範囲。",
    )
    st.caption(f"推定値は **{auto.mean_relative_humidity * 100:.0f} %**")
st.caption(
    "気温・湿度は日付と日射から推定した値が入っている。"
    "ハウスの実測があるときだけ打ち替える。"
    "日付か「きょうの空」を変えると推定し直される。"
)
# 日射を打ち替えると、気温・湿度の欄は推定し直されない（remember_first_default 参照）。
# そのままでは画面の潅水量とECの判定が、元の日射の気温・湿度で計算される。
# 運用は「日射は快晴の計算値のまま、少ない日は液肥レシピ側で2回目以降の日射を減らす」
# （2026-11-07 ユーザー決定）なので、打ち替えたときは知らせるだけにする。
if abs(radiation - weather_radiation) > 1e-9:
    st.warning(
        "日射を打ち替えたので、気温・湿度の欄は推定し直されていない"
        f"（いまの日射での推定は {auto.mean_temp_c:.1f} ℃ ／ "
        f"{auto.mean_relative_humidity * 100:.0f} %）。"
        "画面の潅水量とECの判定は欄の値で計算しているので、大きめにずれる。"
        "日射が少ない日の調整は、液肥混入機レシピで2回目以降の日射を減らして行う。"
    )

# --- 上乗せ・CO₂ はふだん触らないので、たたんでおく ---
with st.expander(
    f"⚙ 上乗せ・CO₂ を変える"
    f"（ふだんは上乗せ {LEACHING_FRACTION * 100:.0f}% ／ "
    f"CO₂ は推定値 {auto.mean_co2_ppm:.0f} ppm）",
    expanded=False,
):
    st.caption("塩を流すために水を増やすときや、CO₂の実測があるときだけ開く。")
    extra = st.columns(2)
    with extra[0]:
        st.markdown("**塩を流すための上乗せ [%]**")
        leaching_percent = st.number_input(
            "上乗せ", min_value=0, max_value=150,
            value=int(round(LEACHING_FRACTION * 100)), step=5,
            label_visibility="collapsed",
            help=(
                "0〜150 の範囲。蒸散量に対して何％多く入れるか。"
                "既定の 15% は作業日誌3作期904日の実績から決めた値で、"
                "快晴日の実際の倍率（1.10〜1.23）の中ほど。"
                "★増やしても吸える量は増えず、流亡と土の過湿が進むだけ。"
                "排液の EC が上がったときだけ一時的に増やす。"
            ),
        )
        if leaching_percent == 0:
            st.caption(
                "0% ＝ 蒸散量とちょうど同じ量。"
                "土耕では塩がたまるので、ふだんは 15% にしておく。"
            )
        else:
            st.caption(
                f"蒸散量の {1 + leaching_percent / 100:.2f} 倍を入れる。"
                f"実績（3作期904日）の通算は 1.09 倍、快晴日は 1.10〜1.23 倍。"
            )
    with extra[1]:
        st.markdown("**日中の平均CO₂ [ppm]**")
        manual_co2 = st.number_input(
            "CO2", min_value=300.0, max_value=1500.0,
            value=co2_default, step=10.0, format="%.0f",
            label_visibility="collapsed",
            key=co2_key,
            help="300〜1500 の範囲。",
        )
        # 今作のCO₂のずれ（core/advisor.py）は期限つき。いつまで効くかを見せる。
        departure_until = CO2_DEPARTURE_THIS_SEASON.last_date
        if co2_departure_for_date(target_date) is not None:
            st.caption(
                "推定値は今作の実測に合わせてある"
                f"（{departure_until.month}月{departure_until.day}日まで）。"
                "くもりの日はグロウを動かさない前提。"
            )
        else:
            st.caption(
                "推定値は去年の作期の水準。今作に合わせた分は"
                f" {departure_until.year}年{departure_until.month}月"
                f"{departure_until.day}日で終わっている。"
            )

# 日射の読みかえ結果
# 外の日射は物理の透過率で、実質日射はレシピの取り決めで割る。別の仕事なので別の値。
forecast_outside_mj = radiation / transmittance_today
effective_mj = radiation / recipe_coef * film_factor

if radiation > clear_mj * 1.05:
    st.warning(
        f"入れた日射 {radiation:.1f} MJ/m² は、この日の快晴の計算値 "
        f"{clear_mj:.1f} MJ/m² を {(radiation / clear_mj - 1) * 100:.0f}% "
        f"上回っている。τ を上げるか、値を見直すこと。"
    )


# =============================================================================
# 2. 計算
# =============================================================================

forecast = forecast_from_date(
    radiation, target_date,
    temp_c=manual_temp,
    relative_humidity=manual_rh / 100.0,
    co2_ppm=manual_co2,
)
water_settings = WaterBalanceSettings(
    root_zone_depth_m=root_depth,
    wetted_fraction=wetted,
    max_uptake_mm_per_day=max_uptake,
)
# advise に渡す条件。下で「推定の天気のまま」の計算にも同じものを使うので、
# 1か所にまとめておく（片方だけ直して食い違うのを防ぐ）。
advise_conditions = dict(
    house=house,
    lai=lai,
    start_water_content=water_content_from_potential(potential_from_pf(start_pf)),
    leaching_fraction=leaching_percent / 100.0,
    wind_speed_m_per_s=wind,
    water_balance_settings=water_settings,
    recipe_radiation_coef=recipe_coef,
    film_degradation_factor=film_factor,
)
advice = advise(forecast, **advise_conditions)

# --- 気温・湿度・CO₂ を打ち替えたぶんを、レシピの水に効かせる（2026-11-07）---
#
# 【何が困っていたか】
# レシピ側の1日の潅水量は「表の量 × (1+上乗せ) × 絞りの比」で決まる。
# 表（transpiration_curve）は推定の気温・湿度で作っており、
# 絞りの比（いまの10MJあたり ÷ 受け取った10MJあたり）は受け取った直後は 1。
# だから、ここで気温・湿度を打ち替えて画面の10MJあたりが変わっても、
# レシピの水の量は変わっていなかった
# （11/7 快晴・中央で +3℃ のとき、画面 2.37 ／ レシピ 2.13 L/m²）。
#
# 【どう直したか】
# 打ち替えた日だけ、レシピへ渡す表の全点に
#     天気の比 ＝ 打ち替えた天気での蒸散 ÷ 推定の天気での蒸散
# を掛ける。比は入れた日射のところで出す。日中に日射が外れてレシピ側で
# 立て直すときも、この朝の比のまま掛かる（近似）。
#
# ★打ち替えていない日（3つの欄とも触っていない）は比を出さず、表をそのまま渡す。
#   リンクは今までと1文字も変わらない。
#
# 【「触った」の見分け方】
# 欄の値を、その欄が最初に作られたときの初期値（remember_first_default）と比べる。
# 「いまの推定値」と比べてはいけない。日射を打ち替えると欄は推定し直されず
# 古い値のまま残るので、触っていなくても違って見え、比が大きく出てしまう
# （5/15 に日射を 3.6 MJ に打ち替えると、触っていないのに 2.6 倍になっていた）。
#
# 【比の分子】
# 触った欄は打ち替えた値、触っていない欄は「いまの日射での推定値」で計算する。
# 日射を打ち替えて古いまま残った欄を、レシピの水に持ち込まないため。
# 日射を快晴の計算値のまま使う運用（2026-11-07 ユーザー決定）なら、
# 古い欄は生じないので、画面の計算と同じ天気になる。
first_defaults = st.session_state["first_defaults"]
temp_touched = manual_temp != first_defaults[temp_key]
rh_touched = manual_rh != first_defaults[rh_key]
co2_touched = manual_co2 != first_defaults[co2_key]
weather_overridden = temp_touched or rh_touched or co2_touched
if weather_overridden:
    intended_forecast = forecast_from_date(
        radiation, target_date,
        temp_c=manual_temp if temp_touched else auto.mean_temp_c,
        relative_humidity=(
            manual_rh / 100.0 if rh_touched else auto.mean_relative_humidity),
        co2_ppm=manual_co2 if co2_touched else auto.mean_co2_ppm,
    )
    intended_transpiration = advise(
        intended_forecast, **advise_conditions).transpiration_l_per_m2
    estimated_transpiration = advise(auto, **advise_conditions).transpiration_l_per_m2
    if estimated_transpiration <= 0.0:
        raise ValueError(
            f"推定の天気での蒸散量が {estimated_transpiration} L/m² で、"
            f"打ち替えの比が出せない（日射 {radiation:.2f} MJ/m²・"
            f"{target_date}・LAI {lai:.2f}）。"
        )
    weather_ratio = intended_transpiration / estimated_transpiration
else:
    weather_ratio = 1.0
# ★入れた日射を渡して、同じくらいの明るさだった日だけを選んでもらう。
# 渡さないと天気を問わない平均になり、快晴の計算値と曇りこみの平均を
# 並べることになってしまう（10月なら 1.7 倍も違う）。
history = lookup(target_date, house, sensor_radiation_mj=radiation)

# 飽差（VPD）＝ 空気があとどれだけ水蒸気を受け取れるかの余力。蒸散の駆動力。
# 日中と夜で別々に出す。夜は暖房の設定温度の水準を使っている（config 第9-4節）。
day_vpd_kpa = (
    saturation_vapor_pressure_kpa(forecast.mean_temp_c)
    - forecast.mean_vapor_pressure_kpa
)
night_saturation_kpa = saturation_vapor_pressure_kpa(forecast.night_temp_c)
night_vpd_kpa = night_saturation_kpa - forecast.night_vapor_pressure_kpa
night_rh = forecast.night_vapor_pressure_kpa / night_saturation_kpa


# =============================================================================
# 3. 結果の要点（色のついた囲み）
# =============================================================================

st.divider()

panel(
    "液肥混入機レシピに入れる数字",
    f"""
    <div style="font-size:2.2rem; font-weight:800; line-height:1.2;">
      {advice.water_per_10mj_l_per_m2:.2f} <span style="font-size:1.1rem">L/m²</span>
    </div>
    <div style="margin:0.3rem 0 0.7rem 0;">「10MJあたり潅水量」の欄に入れる</div>
    <table style="width:100%; border-collapse:collapse;">
      <tr><td>日射予測の欄に入れる値</td>
          <td style="text-align:right"><b>{advice.sensor_radiation_mj:.1f}</b> MJ/m²</td></tr>
    </table>
    <div style="margin-top:0.6rem; font-size:0.85rem; opacity:0.85;">
      日射予測は<b>ハウス内センサー基準</b>のまま入れる。
      ÷透過率 ×フィルム係数 はレシピ側がやる。
    </div>
    """,
    accent="#1b7a3d",
    background="#eaf6ee",
)

# 日射ごとの蒸散量の表。レシピへ渡す（組み立ては第7節の末尾）。
# ★ここで作るのは、下の「この日の前提条件」でも点数を見せるため。
curve = transpiration_curve(target_date, lai, wind)
# レシピへ渡すのは、気温・湿度・CO₂ の打ち替えを効かせた表（第2節の weather_ratio）。
# 打ち替えていない日は curve そのもの（掛け算もしない＝数字が1桁もずれない）。
curve_for_recipe = (
    tuple(value * weather_ratio for value in curve)
    if weather_overridden else curve
)

# ★液肥混入機レシピへのリンクは**第7節の末尾**に移した（2026-10-06）。
#   N量もリンクで渡すようになり、それが決まるのは第7節だから。
#   潅水とNの両方が決まってから1つのボタンで渡す形にしてある。

# 前提条件はふだん見なくてよいので、たたんでおく。
# 数字が思ったのと違うときに、ここを開いて元をたどる。
with st.expander("📋 この日の前提条件", expanded=False):
    panel(
        "この日の前提条件",
        f"""
        <table style="width:100%; border-collapse:collapse;">
          <tr><td>実質日射（10MJあたりの分母）</td>
              <td style="text-align:right"><b>{advice.effective_radiation_mj:.1f}</b> MJ/m²</td></tr>
          <tr><td>日中の平均気温</td>
              <td style="text-align:right"><b>{forecast.mean_temp_c:.1f}</b> ℃</td></tr>
          <tr><td>日中の平均湿度</td>
              <td style="text-align:right"><b>{forecast.mean_relative_humidity * 100:.0f}</b> %
              （飽差 <b>{day_vpd_kpa:.2f}</b> kPa）</td></tr>
          <tr><td>日中の平均CO₂</td>
              <td style="text-align:right"><b>{forecast.mean_co2_ppm:.0f}</b> ppm</td></tr>
          <tr><td>夜（日没〜日の出）</td>
              <td style="text-align:right"><b>{forecast.night_temp_c:.1f}</b> ℃ ／
              <b>{night_rh * 100:.0f}</b> %
              （飽差 <b>{night_vpd_kpa:.2f}</b> kPa）</td></tr>
          <tr><td>葉の枚数 ／ LAI</td>
              <td style="text-align:right"><b>{leaves_per_m2:.1f}</b> 枚/m² ／ <b>{lai:.2f}</b></td></tr>
        </table>
        """,
        accent="#1f6f8b",
        background="#eaf4f8",
    )


# =============================================================================
# 4. その日の見通し
# =============================================================================

st.subheader("その日の見通し")

# 日射の2つは「この日の前提条件」から移してきた。
# どの明るさを前提にした数字なのかが、開かなくても分かるようにするため。
radiation_columns = st.columns(2)
radiation_columns[0].metric(
    "気象予報の全天日射量", f"{forecast_outside_mj:.1f} MJ/m²",
    help=(
        "ハウスの外の日射。気象庁やウェザーニュースの予報値と"
        "直接くらべられる。ハウス内の値 ÷ その日の透過率。"
    ),
)
radiation_columns[1].metric(
    "ハウスの中の日射", f"{advice.sensor_radiation_mj:.1f} MJ/m²",
    help=(
        "作物が実際に浴びる光。蒸散の計算に使っているのはこの値。"
        "液肥混入機レシピの「日射予測」の欄にもこの値を入れる。"
    ),
)

columns = st.columns(4)
columns[0].metric("予測蒸散量", f"{advice.transpiration_l_per_m2:.2f} L/m²")
columns[1].metric(
    "合計潅水量", f"{advice.recommended_irrigation_l_per_m2:.2f} L/m²",
    help="蒸散量に上乗せ分を足したもの。1日ぶんの合計。",
)
columns[2].metric(
    "10アールあたり",
    f"{advice.recommended_irrigation_l_per_m2 * M2_PER_10A / 1000:.2f} t",
    help="10アール＝1000m²。L/m² の値がそのまま t/10a になる。",
)
columns[3].metric("正午前後の蒸散", f"{advice.peak_transpiration_mm_per_h:.2f} mm/h")

# --- 過去の実績と並べる（★同じくらいの明るさの日どうしで比べる）---
if history is not None:
    if history.matched_brightness:
        headline = f"同じ明るさの日（{history.median_radiation_mj:.1f} MJ 前後）"
        note = (
            f"入れた日射 {radiation:.1f} MJ/m² に近い日だけを選んである。"
            f"前後{history.window_days}日・{history.days}日ぶん。"
        )
    else:
        headline = "同じ時期の全部の天気"
        note = (
            f"日射 {radiation:.1f} MJ/m² に近い日が足りなかったので、"
            f"天気を問わない値を出している。明るさがそろっていないので"
            f"読むときは気をつけること。"
        )

    compare = st.columns(4)
    compare[0].metric(
        "実績・ふだん", f"{history.median_l_per_m2:.2f} L/m²",
        delta=f"{advice.recommended_irrigation_l_per_m2 - history.median_l_per_m2:+.2f} "
              f"L/m² との差",
        delta_color="off",
        help=f"{headline}の中央値。{note}",
    )
    compare[1].metric(
        "実績・最大", f"{history.max_l_per_m2:.2f} L/m²",
        help=f"{headline}でいちばん多く出した日。",
    )
    compare[2].metric("実績・平均", f"{history.mean_l_per_m2:.2f} L/m²")
    compare[3].metric(
        "集計した日数", f"{history.days} 日",
        help=f"{history.season_range} 年産の記録から。前後{history.window_days}日。",
    )
    ratio = (
        advice.recommended_irrigation_l_per_m2 / history.median_l_per_m2
        if history.median_l_per_m2 > 0 else 0.0
    )
    st.caption(
        f"**比べたのは「{history.basis}」。**"
        f"モデルの合計潅水量は、そのふだんの量の **{ratio:.2f} 倍**。"
        f"　出どころ: {describe_source()}。"
        f"**この実績はモデルの計算にはいっさい使っていない**（答え合わせ用）。"
    )
    if not history.matched_brightness:
        st.info(
            "同じ明るさの日が足りず、天気を問わない値で比べている。"
            "晴れの日の計算値を曇りこみの平均と並べることになるので、"
            "モデルが大きめに見えるのはふつう。"
        )
else:
    st.caption(
        f"この時期（{target_date.month}月{target_date.day}日前後）は"
        f"潅水の記録が足りないので、過去との比較は出せない。"
    )

columns = st.columns(4)
columns[0].metric("地下へ抜ける量", f"{advice.expected_drainage_l_per_m2:.2f} L/m²")
columns[1].metric("流亡率", f"{advice.drainage_fraction * 100:.0f}%")
columns[2].metric("夕方の土壌 pF", f"{advice.end_pf:.2f}")
columns[3].metric(
    "最小空気率",
    f"{advice.min_air_filled_porosity * 100:.1f}%",
    delta=f"{(advice.min_air_filled_porosity - 0.10) * 100:+.1f} ポイント",
    delta_color="normal",
    help="根の呼吸には 10% 以上ほしい。",
)

for warning in advice.warnings:
    st.warning(warning)

if month in MONTHS_WITH_WEAK_DATA:
    st.warning(
        f"**{month}月は「平年なみ」が当てにならない。**"
        f"平年の曲線は 2025年9月〜2026年6月の実測に当てはめたもので、"
        f"7・8月は栽培しておらず外挿になっている。"
        f"あとから入ったデータと比べると、この時期は平年が実測より"
        f"2〜4割低く出る（7月 0.73倍・8月 0.62倍・9月 0.77倍）。"
        f"「快晴」からの割合で見るか、日射・気温・湿度を手で入れたほうがよい。"
    )

_day = solar_day_from_date(target_date)
_share = radiation / clear_mj if clear_mj > 0 else 0.0
st.caption(
    f"平年（{target_date.month}月{target_date.day}日）のハウス内日射は "
    f"{normal_mj:.1f} MJ/m²。今日はそれより {radiation - normal_mj:+.1f} MJ/m² "
    f"{'明るい' if radiation >= normal_mj else '暗い'}見込み。"
    f"入れた日射は快晴の **{_share * 100:.0f}%**。　／　"
    f"可照時間 **{_day.daylength_h:.1f} 時間**"
    f"（日の出 {_day.sunrise_h:.2f} ／ 南中 {_day.solar_noon_h:.2f} ／ "
    f"日の入り {_day.sunset_h:.2f} 時）"
)


# =============================================================================
# 5. 潅水基準を変えたらどうなるか
# =============================================================================

st.divider()
st.subheader("潅水基準を変えたらどうなるか")

# ★たたんである（2026-10-07）。
#
# 【なぜ expander ではなく toggle なのか】
# Streamlit は画面を上から下まで毎回ぜんぶ実行する。expander で見た目を
# たたんでも、**中身の計算は走ってしまう**。この表は steady_state を7回
# 呼ぶので 2.71 秒かかり、たたんでも速くならない。
# toggle なら押すまで if の中に入らないので、本当に計算をしないで済む。
#
# 【隠してよい内容か】
# この表と警告は「もし L/10MJ を 1.0〜4.0 に変えたら」という**仮の話**で、
# 今日の潅水の判断そのものではない。今日の値についての警告は第3節に出る。
# だから見たいときだけ出す形にしてよい。
show_basis_table = st.toggle(
    "表を出す（計算に2〜3秒かかる）",
    value=False,
    help=(
        "L/10MJ を 1.0〜4.0 で振って、同じ天気が毎日つづいたときの"
        "落ち着き先（流亡率・pF・空気率）を出す。"
        "毎朝見るものではないので、押したときだけ計算する。"
    ),
)
st.caption(
    "実務で使う **L/10MJ**（実質日射10MJあたりの潅水量）で振ったときに、"
    "流亡・pF・空気率がどう落ち着くか。"
    "**同じ天気が毎日つづいたときの落ち着き先**を出している。"
)

if show_basis_table:
    outcomes = irrigation_basis_outcomes(
        effective_radiation_mj=advice.effective_radiation_mj,
        potential_transpiration_mm=advice.transpiration_l_per_m2,
        root_zone_depth_m=root_depth,
        wetted_fraction=wetted,
        max_uptake_mm_per_day=max_uptake,
        start_water_content=water_content_from_potential(
            potential_from_pf(start_pf)),
    )
    unsettled = [r["潅水基準 [L/10MJ]"] for r in outcomes if not r["落ち着いたか"]]
    # 表に出すのは「落ち着いたか」以外の列（あれは下の警告で使う内部の値）
    rows = [{k: v for k, v in r.items() if k != "落ち着いたか"} for r in outcomes]
    st.dataframe(rows, width="stretch", hide_index=True)

    if unsettled:
        st.warning(
            f"**{'・'.join(f'{b:.1f}' for b in unsettled)} L/10MJ は落ち着かない。**"
            f"潅水が蒸散に足りず、土が乾きつづける。"
            f"表の pF はその時点の値で、日を追うごとにさらに上がる（＝もっと乾く）。"
        )

    # 落ち着かない行はひとつ上で別に知らせているので、ここでは除く
    dry_rows = [
        r for r in rows
        if r["夕方 pF"] >= 2.7 and r["潅水基準 [L/10MJ]"] not in unsettled
    ]
    if dry_rows:
        st.warning(
            f"**{'・'.join(f'{r['潅水基準 [L/10MJ]']:.1f}' for r in dry_rows)} "
            f"L/10MJ は乾かしすぎ。**"
            f"落ち着いてはいるが、それは土が乾いて根が吸えなくなり、"
            f"蒸散が潅水量まで抑えられた結果（教科書 式9.22）。"
            f"**落ち着いた＝健全、ではない。**pF と蒸散量を必ず見ること。"
        )

st.caption(
    f"いまの見立て（上乗せ {leaching_percent}%）は "
    f"**{advice.water_per_10mj_l_per_m2:.2f} L/10MJ** にあたる。"
    f"デルフィのコーチ値は 1.5〜3.0 L/10MJ。"
    f"蒸散量が潅水を増やしても頭打ちになるのは、圃場容水量を超えた水が"
    f"吸水能力を増やさないため（式9.20 で有効水分度が1で頭打ちになる）。"
    f"余った水は地下へ抜けるだけ。"
)
st.caption(
    "**空気率は鵜呑みにしないこと。**目安の10%を下回る値が出るが、"
    "実際に栽培できている以上、実測していない前提"
    "（飽和透水係数・根群域の深さ・点滴で濡れる面積の割合）の"
    "どれかが実態と合っていない可能性がある。"
)


# =============================================================================
# 6. 光合成（参考）
# =============================================================================

st.divider()
st.subheader("その日の光合成（参考）")
st.caption(
    "★蒸散より信頼度が低い。実収量から逆算すると約3倍足りない。"
    "日ごとの上下や季節の傾向を見るぶんには使えるが、絶対量は当てにしない。"
)

columns = st.columns(3)
columns[0].metric("CO₂ 固定量", f"{advice.co2_fixed_g_per_m2:.1f} g/m²")
columns[1].metric("糖の生産量", f"{advice.sugar_g_per_m2:.1f} g/m²")
columns[2].metric(
    "10アールあたりの糖",
    f"{advice.sugar_g_per_m2 * M2_PER_10A / 1000:.1f} kg",
)


# =============================================================================
# 7. 施肥のめやす（N量とEC）
# =============================================================================
# 【出口はひとつ】
# 液肥混入機レシピの「1日のN量」に入れる数字を出す。
# 潅水が「10MJあたり潅水量」を手渡しているのと同じ形。
#
# 【役割分担】★2026-10-03 に入れ替えた
#   主（量を決める）… N需要から。目標収量から逆算し、受光量で日に配る
#   従（挟む）      … 給液ECの帯。危ない側に出たときだけ効く
#
# 以前は「EC目標から」を既定にしていた。これは誤りだった。
# 公的な施肥基準はすべて「1日のN量」で書かれており、EC一定の管理は
# 草勢過多・異常茎・尻腐果の原因として報告されている。
# さらにこの圃場の2025年の土壌診断（硝酸態窒素 16.9 mg/100g）が、
# EC目標で流し続けると溜まることを実際に示していた。
# 出典と経緯は config 第11-7節の撤回文と第11-8節。
#
# 「EC目標から」は比較用に残してある（デルフィの指導の形を見るため）。

st.divider()
st.subheader("🧪 施肥のめやす")

fert_row = st.columns([1.1, 1.3, 1])
with fert_row[0]:
    target_yield = st.number_input(
        "目標収量 [kg/m²]",
        min_value=10.0, max_value=50.0,
        value=TARGET_FRESH_YIELD_KG_PER_M2, step=0.5,
        help="作期を通した果実生重。直近4作期の中央ハウスは 30.4〜31.7。",
    )
with fert_row[1]:
    fert_mode = st.radio(
        "決め方",
        ("N需要から＋ECの帯で挟む（推奨）", "EC目標から（比較用）"),
        help=(
            "量はN需要で決め、給液ECが月別の帯から外れたときだけ戻す。"
            "公的な施肥基準はすべて1日のN量で書かれている（config 第11-8節）。"
            "「EC目標から」はデルフィの指導の形を見るための比較用。"
        ),
    )
with fert_row[2]:
    fert_n_fraction = st.number_input(
        "肥料のN比",
        min_value=0.01, max_value=0.50,
        value=FERTILIZER_N_FRACTION_DEFAULT, step=0.005, format="%.3f",
        help="トケル養液配合1号なら 0.100。レシピ側で選んでいる肥料に合わせる。",
    )

# --- N需要から出す（作期の合計と、その日の取り分）---
fert_advice = advise_fertilizer_n(
    target_date, advice.sensor_radiation_mj, target_yield)

# --- 1週間の目標（快晴が7日つづいた場合）---
#
# 【なぜ快晴基準なのか】
# レシピ側の「1週間で使いたいN量」は `nday = nweek ÷ 7` と割るだけなので、
# 快晴7日ぶんの合計を渡さないと、向こうで割った値とこちらの日別の値がずれる。
# レシピの欄にも「快晴が7日つづいた場合の量」と書いてある。
#
# ★快晴日射は日付で変わる（冬は少なく夏は多い）ので、
#   1つの値を7回ではなく、日ごとの快晴値を並べて渡す。
#   透過率は基準値（transmittance_base）で揃える。画面で τ を触っても
#   週の目標がぶれないようにするため。
clear_week_radiations = [
    sensor_basis_radiation_mj(
        target_date + dt.timedelta(days=offset),
        tau=clear_sky_tau((target_date + dt.timedelta(days=offset))
                          .timetuple().tm_yday),
        cover_transmittance=transmittance_base,
    )
    for offset in range(WEEK_DAYS)
]
fert_week = advise_fertilizer_n_week(
    target_date, clear_week_radiations, target_yield)

default_feed_ec = OPERATED_FEED_EC_BY_MONTH.get(target_date.month, 0.0)
band_low, band_high = FEED_EC_BAND_BY_MONTH[target_date.month]
irrigation_l = advice.recommended_irrigation_l_per_m2
use_ec_mode = fert_mode.startswith("EC")

if use_ec_mode:
    # --- 比較用: EC目標から出す ---
    # ★key に日付を入れておく。日付を変えたら、その月の運用値が初期値として
    #   入り直す（既存の τ・透過率の欄と同じ作法）。
    feed_ec_target = st.number_input(
        f"目標の給液EC [dS/m]（{target_date.month}月の運用値 "
        f"{default_feed_ec:.2f}／帯 {band_low:.2f}〜{band_high:.2f}）",
        min_value=0.0, max_value=3.0,
        value=float(default_feed_ec), step=0.05, format="%.2f",
        key=f"feed_ec_{target_date}",
        help=(
            "運用値は実績から逆算したもの（config 第11-7節）。"
            "12月が最大 1.55、5〜6月が最小 0.40〜0.43。"
            "肥料のEC係数 1.0・原水 0.18 は実測（2026-11）。"
            "どの月も帯の中に収まっている。"
        ),
    )
    daily_n = daily_n_from_feed_ec(
        feed_ec_target, irrigation_l, fert_n_fraction)
    feed_ec_shown = feed_ec_target
    banded = None
else:
    # --- 推奨: N需要から出し、ECの帯で挟む ---
    banded = clamp_daily_n_to_ec_band(
        fert_advice.daily_n_kg_per_10a, irrigation_l,
        target_date.month, fert_n_fraction)
    daily_n = banded.daily_n_kg_per_10a
    feed_ec_shown = banded.feed_ec_ds_per_m

n_mg_per_l_shown = (
    daily_n / irrigation_l * 1000.0) if irrigation_l > 0 else 0.0

planting_note = (
    '<div style="margin-top:0.6rem;"><b>定植前なので液肥は出さない。</b></div>'
    if fert_advice.before_planting else ""
)
# 帯に当たったかどうかを囲みの中に書く。黙って値を変えないため。
if banded is not None and banded.is_clamped:
    band_note = (
        f'<div style="margin-top:0.6rem; font-weight:700;">'
        f'ECの帯に当たったので戻した</div>'
        f'<div style="font-size:0.9rem;">{banded.describe()}</div>'
    )
elif banded is not None:
    band_note = (
        f'<div style="margin-top:0.6rem; font-size:0.9rem;">'
        f'帯（{band_low:.2f}〜{band_high:.2f} dS/m）の中なので、'
        f'ECは何もしていない</div>'
    )
else:
    band_note = (
        f'<div style="margin-top:0.6rem; font-size:0.9rem;">'
        f'比較用のEC目標モード。帯は {band_low:.2f}〜{band_high:.2f} dS/m</div>'
    )

panel(
    "液肥混入機レシピに入れる数字（N量）",
    f"""
    <div style="font-size:2.2rem; font-weight:800; line-height:1.2;">
      {daily_n:.3f} <span style="font-size:1.1rem">kg-N/10a</span>
    </div>
    <div style="margin:0.3rem 0 0.7rem 0;">「1日に流したいN量」の欄に入れる。
      <b>元肥を引く前の値</b>で、レシピの設定に登録した元肥のぶんは
      レシピ側で引く（作期の総量
      {fert_advice.season_fertilizer_kg_per_10a:.1f} kg-N/10a に対する割合で）</div>
    <div style="font-size:1.5rem; font-weight:800; line-height:1.2;">
      {fert_week.week_n_kg_per_10a:.3f}
      <span style="font-size:1rem">kg-N/10a ／ 1週間</span>
    </div>
    <div style="margin:0.2rem 0 0.7rem 0; font-size:0.9rem;">
      「1週間で使いたいN量」の欄に入れる（快晴が{WEEK_DAYS}日つづいた場合）
    </div>
    <table style="width:100%; border-collapse:collapse;">
      <tr><td>給液EC</td>
          <td style="text-align:right"><b>{feed_ec_shown:.2f}</b> dS/m</td></tr>
      <tr><td>　{target_date.month}月の帯</td>
          <td style="text-align:right">{band_low:.2f} 〜 {band_high:.2f} dS/m</td></tr>
      <tr><td>液肥のN濃度</td>
          <td style="text-align:right"><b>{n_mg_per_l_shown:.0f}</b> mg-N/L</td></tr>
      <tr><td>そのときの潅水量</td>
          <td style="text-align:right">{irrigation_l:.2f} L/m²</td></tr>
    </table>
    {band_note}
    {planting_note}
    """,
    accent="#1b5e7a" if not fert_advice.before_planting else "#8a6d00",
    background="#eaf2f6" if not fert_advice.before_planting else "#fdf6e0",
)

st.caption(
    "この数字をレシピの「N量」欄に入れると、設定倍率が決まる。"
    "レシピ側は倍率を固定するので、日中に潅水量を変えてもECは一定のまま、"
    "N量だけが潅水量に合わせて増減する。"
)
with st.expander(
        f"1週間の目標の内訳（快晴が{WEEK_DAYS}日つづいた場合）"):
    st.caption(
        f"レシピ側の「1週間で使いたいN量」は `1日N量 = 週N量 ÷ 7` と割るだけ。"
        f"だから**快晴{WEEK_DAYS}日ぶんの合計**を渡す。"
        f"快晴日射は日付で変わるので、1つの値を{WEEK_DAYS}回ではなく"
        f"日ごとの値を並べて足している。"
    )
    week_rows = []
    for offset, radiation_clear in enumerate(clear_week_radiations):
        day_date = target_date + dt.timedelta(days=offset)
        day_advice = advise_fertilizer_n(day_date, radiation_clear, target_yield)
        week_rows.append({
            "日付": day_date.isoformat(),
            "快晴日射 MJ/m²": round(radiation_clear, 1),
            "受光量 MJ/m²": round(day_advice.light_capture_mj, 1),
            "N量 kg/10a": round(day_advice.daily_n_kg_per_10a, 4),
            "備考": "定植前" if day_advice.before_planting else "",
        })
    st.dataframe(week_rows, width="stretch", hide_index=True)
    st.write(
        f"| | |\n|---|---|\n"
        f"| 1週間の合計（★レシピに入れる） | "
        f"**{fert_week.week_n_kg_per_10a:.3f}** kg-N/10a |\n"
        f"| 7で割った1日ぶん | "
        f"{fert_week.daily_n_kg_per_10a:.4f} kg-N/10a |\n"
        f"| 今日の分（入れた日射 "
        f"{advice.sensor_radiation_mj:.1f} MJ/m² のとき） | "
        f"{fert_advice.daily_n_kg_per_10a:.4f} kg-N/10a |\n"
        f"| 作期に対する取り分 | {fert_week.share * 100:.2f}% |\n"
    )
    st.caption(
        f"今日の分が7で割った値より少なければ、今日は快晴より暗いということ。"
        f"{fert_week.describe()}。"
    )
    st.caption(
        "★**週で見るのに意味がある。**Nの吸収はその日の光合成と日単位では"
        "一致しない（植物は硝酸を液胞に貯める）。7〜10日でならして見るのが"
        "現実的で、レシピ側が週の欄を持っているのもそのため。"
    )

# -----------------------------------------------------------------------------
# 7-2. 液肥混入機レシピへそのまま渡す（段7）
# -----------------------------------------------------------------------------
# 【なぜリンクで渡すのか】（2026-10-01）
# レシピアプリは記録をスプレッドシートに持ち、電波が無くても動く。
# この画面に取り込むとその2つを失うので、数字だけ渡して役割を分ける。
#
# 【渡すもの】
#   need   … 10MJあたり潅水量 [L/m²]
#   eday   … 1日の日射予測 [MJ/m²]
#   leach  … 塩を流すための上乗せ [%]
#   curve  … 日射ごとの蒸散量の表。日中に日射が外れたとき、レシピ側が
#            直線ではなく曲がりを保ったまま1日の合計を出し直せる。
#   coef / film … レシピ側の設定とずれていないかを向こうで照合するため。
#   nday   … その日のN量 [kg-N/10a]。ECの帯で挟んだあとの値
#   nweek  … 1週間の目標 [kg-N/10a]（快晴が7日つづいた場合）
#   master … どれを「主」にするか。**"n"（nday）を主にする**
#   nmjd / nmj … ハウス内の日射 1 MJ あたりのN量 [g-N/10a] を週ごとに並べた表
#            （2026-12-30 追加）。レシピ側が「11月1日から要る量」を出すのに使う。
#
# 【nmj：足りない分をレシピ側で補うための表】（2026-12-30 ユーザー承認）
# 潅水しなかった日はNも入らないので、暗い日が続くと計画より少なくなる。
# レシピ側は「その日の日射 × この表」を11月1日から足して要る量を出し、記録にある
# 入れた量との差がたまっていたら、給液ECを1回に 0.1 dS/m までゆっくり上げて補う。
# 記録と日ごとの日射を持っているのはレシピ側なので、差し引きは向こうでやる。
# 施肥の式（葉の枚数の計画・受光率・総量）の写しをレシピに作らないよう、
# 値だけを渡す。木曜ごとに並べるのは、葉の枚数の計画が木曜を節にした折れ線だから
# （core.canopy.leaf_count_per_m2）。間の日はレシピ側で直線で結ぶ。
#
# 【なぜ nday を主にするのか】
# レシピ側は master="nweek" だと `nday = nweek ÷ 7` と割る。これは
# 「天気に関係なく毎日同じN量」になり、暗い日に倍率が上がってしまう。
# こちらは N需要を受光量に比例させているので、日射が落ちればN量も落ちる。
# そのとき潅水量も落ちるので、**倍率はほぼ動かないのが正しい**
# （必要ECの変化は 10月 +4%・5月 −1%。ただし冬は +38% で例外）。
#
# 【ボタンを2か所に置く理由】（2026-10-07 ユーザー指定）
# 日中はスマホで使う。画面を下まで繰らないと出口に届かないのは不便なので、
#   ・画面の一番上（上で場所だけ取ってある recipe_button_top）
#   ・この「入れる数字」の囲みのすぐ下
# の2か所に同じものを出す。どちらを押しても同じ。
#
# ★中央と東の両方に入る。どれも面積あたりの値なのでハウスで変わらない。
#   house はどちらのタブを開くかを決めるだけ。
#
# 【ハウスごとの割合】（2026-11-07 ユーザー指定）
# 画面の一番上で 100% 以外を選んだハウスにだけ、次の2つを足す。
#   pct_<ハウス>  … 潅水の割合 [%]（整数）
#   nday_<ハウス> … そのハウスの1日のN量 [kg-N/10a]
# 水はレシピ側で「10MJあたり ＝ need × 割合」として絞りの比に乗せる。
# N量は core.salinity.daily_n_for_reduced_irrigation で、減らした水で
# ECの帯にかけ直した値（帯に収まる限りN量は据え置き＝倍率を下げる。
# 上限に当たったら上限で止める）。
# 比較用の「EC目標から」では、ECを据え置くのでN量を割合どおりに減らす。
# ★全ハウス 100% なら何も足さない。リンクは今までと1文字も変わらない。



def n_per_mj_table(
    date: dt.date, yield_target: float,
) -> tuple[dt.date, list[float]]:
    """ハウス内の日射 1 MJ/m² あたりのN量 [g-N/10a] を、木曜ごとに並べる。

    始まりは、その作期の11月1日の直前（か当日）の木曜。終わりは、その日の
    14日先を過ぎた最初の木曜（毎日リンクを押さなくても表が足りるように先まで渡す）。
    11月より前の日付でも、始まりの木曜から2点は渡す。

    施肥の式は日射に比例するので、1 MJ のときのN量がそのまま「1 MJ あたり」になる。
    nday と同じく元肥を引く前の値。
    """
    season_year = date.year if date.month >= 8 else date.year - 1
    november_first = dt.date(season_year, 11, 1)
    # 木曜は weekday() で 3。11月1日以前でいちばん近い木曜まで戻る
    first = november_first - dt.timedelta(
        days=(november_first.weekday() - 3) % 7)
    last_needed = max(date + dt.timedelta(days=14), first + dt.timedelta(days=7))
    values = []
    thursday = first
    while True:
        n_g = (advise_fertilizer_n(thursday, 1.0, yield_target)
               .daily_n_kg_per_10a * 1000.0)            # kg → g
        # 7月は作期の外なので 0 になる。そのまま並べると、6月末の数日が
        # 0 へ向かう直線で読まれて小さく出るので、最後の値を延ばしておく。
        values.append(n_g if n_g > 0.0 or not values else values[-1])
        if thursday >= last_needed:
            return first, values
        thursday += dt.timedelta(days=7)


house_n = {}            # ハウス → BandedDailyN（EC目標モードでは None）
house_n_value = {}      # ハウス → レシピへ送る1日のN量 [kg-N/10a]
for name, percent in house_percent.items():
    if percent == 100:
        continue
    share = percent / 100.0
    if use_ec_mode:
        house_n[name] = None
        house_n_value[name] = daily_n * share
    else:
        house_n[name] = daily_n_for_reduced_irrigation(
            daily_n, irrigation_l, share, target_date.month, fert_n_fraction)
        house_n_value[name] = house_n[name].daily_n_kg_per_10a

recipe_params = {
    "house": house,
    "date": target_date.isoformat(),
    "eday": f"{advice.sensor_radiation_mj:.2f}",
    "need": f"{advice.water_per_10mj_l_per_m2:.3f}",
    "leach": f"{leaching_percent:d}",
    "coef": f"{recipe_coef:.2f}",
    "film": f"{film_factor:.2f}",
    "curve": ",".join(f"{value:.4f}" for value in curve_for_recipe),
    "nday": f"{daily_n:.4f}",
    "nweek": f"{fert_week.week_n_kg_per_10a:.3f}",
    "master": "n",
    # 作期に入れるNの総量（元肥＋追肥）。2026-11-14 追加。
    # nday・nweek は元肥を引く前の値なので、レシピ側が登録してある元肥を
    # 「× (総量 − 元肥) ÷ 総量」で引く。元肥は作期ごとにレシピの設定に登録する
    # （潅水アプリは設定を覚えておけないので、引くのはレシピ側）。
    "nsaku": f"{fert_advice.season_fertilizer_kg_per_10a:.2f}",
    # 給液ECの上限と、ECを出す2つの定数。2026-12-13 追加。
    # この画面の帯の判定は欄の気温・湿度（日射を打ち替えても快晴のまま）の水で
    # 計算しているので、暗い日はレシピが実際に流す水より多めの水で見てしまう。
    # レシピ側で実際の水から給液ECを出し、上限を超えたら倍率をそこで止める。
    # 上限の表は config.FEED_EC_BAND_BY_MONTH の1か所だけに置き、レシピに写しは作らない。
    "ecmax": f"{band_high:.2f}",
    "ecw": f"{RAW_WATER_EC_DS_PER_M:.2f}",
    "eck": f"{FERTILIZER_EC_DS_PER_M_PER_G_PER_L:.2f}",
}
# 足りない分を補うための表（上の【nmj】の説明）。2026-12-30 追加。
# 比較用の「EC目標から」では渡さない（量をN需要で決めていないので、差し引きが合わない）。
if not use_ec_mode:
    nmj_first, nmj_values = n_per_mj_table(target_date, target_yield)
    recipe_params["nmjd"] = nmj_first.isoformat()
    recipe_params["nmj"] = ",".join(f"{value:.2f}" for value in nmj_values)
for name, n_value in house_n_value.items():
    recipe_params[f"pct_{name}"] = f"{house_percent[name]:d}"
    recipe_params[f"nday_{name}"] = f"{n_value:.4f}"
recipe_link = RECIPE_APP_URL + "?" + urlencode(recipe_params)

recipe_note = (
    f"潅水 {advice.water_per_10mj_l_per_m2:.2f} L/m²/10MJ ／ "
    f"日射 {advice.sensor_radiation_mj:.1f} MJ/m² ／ "
    f"上乗せ {leaching_percent}% ／ "
    f"1日のN {daily_n:.3f} ／ 1週間のN {fert_week.week_n_kg_per_10a:.3f} kg-N/10a"
)
# 打ち替えを効かせた日と、ハウス別に減らした日は、ボタンの下に書き足す。
# 黙って送る数字を変えないため。どちらも無い日は今までの一行のまま。
if weather_overridden:
    recipe_note += (
        f"<br>気温・湿度・CO₂ の打ち替えで、レシピの水を "
        f"<b>{weather_ratio:.2f} 倍</b>にして送る"
    )
for name, n_value in house_n_value.items():
    banded_house = house_n[name]
    if banded_house is None:
        how = "ECは据え置き"
    elif banded_house.clamped_by == "high":
        how = f"ECの上限 {banded_house.feed_ec_ds_per_m:.2f} で止めた"
    else:
        how = f"N量は据え置き・EC {banded_house.feed_ec_ds_per_m:.2f}"
    recipe_note += (
        f"<br><b>{name} {house_percent[name]}%</b>：潅水 "
        f"{advice.water_per_10mj_l_per_m2 * house_percent[name] / 100:.2f}"
        f" L/m²/10MJ ／ 1日のN {n_value:.3f}（{how}）"
    )

# ボタンの2行目。ハウス別に変えたときは、何％で入るかを書く。
if house_n_value:
    houses_line = "・".join(
        f"{name} {percent}%" for name, percent in house_percent.items()
    ) + " で入る"
else:
    houses_line = "中央・東の両方にこの数字が入る"

# 囲みのすぐ下
st.markdown(recipe_button_html(recipe_link, recipe_note, houses_line),
            unsafe_allow_html=True)
# 画面の一番上（上で取っておいた場所に流し込む）
recipe_button_top.markdown(
    recipe_button_html(recipe_link, recipe_note, houses_line),
    unsafe_allow_html=True)

st.caption(
    "★**量はN需要で決め、ECは帯で挟むだけ**。"
    "公的な施肥基準（道南農試 0.075〜0.60 kg-N/10a・日）はすべてN量で書かれ、"
    "EC一定の管理は草勢過多・異常茎・尻腐果の原因として報告されている"
    "（愛知県 2025）。帯の根拠は config 第11-8節。"
)

# --- 2つの決め方を並べる ---
st.markdown("**決め方を並べる**")
compare = st.columns(3)
compare[0].metric(
    "① N需要から（素）",
    f"{fert_advice.daily_n_kg_per_10a:.3f} kg/10a",
    help="目標収量から逆算した作期の施肥Nを、その日の受光量の取り分で割った値",
)
banded_preview = clamp_daily_n_to_ec_band(
    fert_advice.daily_n_kg_per_10a, irrigation_l,
    target_date.month, fert_n_fraction)
compare[1].metric(
    "② ①をECの帯で挟む ★これを使う",
    f"{banded_preview.daily_n_kg_per_10a:.3f} kg/10a",
    delta=(
        f"{banded_preview.daily_n_kg_per_10a - fert_advice.daily_n_kg_per_10a:+.3f}"
        if banded_preview.is_clamped else "帯の中"
    ),
    delta_color="off",
    help=f"{target_date.month}月の帯 {band_low:.2f}〜{band_high:.2f} dS/m で挟んだ値",
)
compare[2].metric(
    "③ EC目標から（以前の既定）",
    f"{daily_n_from_feed_ec(default_feed_ec, irrigation_l, fert_n_fraction):.3f}"
    f" kg/10a",
    help=(
        f"{target_date.month}月の運用値 EC {default_feed_ec:.2f} dS/m のとき。"
        f"参考として残している"
    ),
)

# --- 作期の見通し ---
with st.expander("作期を通した見通し（N需要の内訳）"):
    st.write(
        f"| | kg-N/10a |\n|---|---|\n"
        f"| 作期の吸収N需要 | {fert_advice.season_uptake_kg_per_10a:.1f} |\n"
        f"| 地力窒素（土が出す分） | {SOIL_N_SUPPLY_KG_PER_10A:.1f} |\n"
        f"| 足りない分 | "
        f"{fert_advice.season_uptake_kg_per_10a - SOIL_N_SUPPLY_KG_PER_10A:.1f} |\n"
        f"| ÷ 利用率 {FERTILIZER_N_EFFICIENCY:.2f} → 作期の施肥N | "
        f"**{fert_advice.season_fertilizer_kg_per_10a:.1f}** |\n"
    )
    st.caption(
        f"実績（中央ハウス・直近4作期）は 47〜51 kg-N/10a。"
        f"作期の平年受光量 {fert_advice.season_light_capture_mj:.0f} MJ/m² に対し、"
        f"この日の取り分は {fert_advice.share * 100:.3f}%。"
    )
    st.caption(
        "★地力窒素と利用率は**対で使う値**。片方だけ動かすと合わなくなる"
        "（config 第10-4・10-5節）。"
    )
    st.write(
        f"**公的基準と突き合わせる**\n\n"
        f"| | kg-N/10a・日 |\n|---|---|\n"
        f"| 道南農試の養液土耕の基準 | 0.075 / 0.15 / 0.30 / 0.60 |\n"
        f"| うちの作期の平均"
        f"（{fert_advice.season_fertilizer_kg_per_10a:.0f} ÷ 約290日） | "
        f"**{fert_advice.season_fertilizer_kg_per_10a / 290.0:.3f}** |\n"
    )
    st.caption(
        "基準の下側の帯に乗る。堆肥と地力があるぶん低めで筋が通っている。"
        "基準の段階は**葉柄の硝酸濃度**で選ぶ方式なので、NO₃メーターがあれば"
        "この表のどこにいるかを年に数回確かめられる（config 第11-8節①）。"
    )

# --- ECが吸水に効く量 ---
with st.expander("そのECは吸水をどれだけ削るか"):
    # 根圏ECは給液ECより濃い。流亡率から濃縮倍率を出す。
    leach = advice.drainage_fraction
    if leach >= 0.02:
        factor = steady_state_concentration_factor(leach)
        root_ec = feed_ec_shown * factor
        factor_note = f"流亡率 {leach * 100:.0f}% → 濃縮 {factor:.1f} 倍"
    else:
        # 流亡がほぼ無い日は落ち着き先が無い。暫定の濃縮倍率で代用する。
        root_ec = feed_ec_shown * FEED_EC_CONCENTRATION_FACTOR_ASSUMED
        factor_note = (
            f"流亡率 {leach * 100:.1f}% では落ち着き先が無い"
            f"（塩は溜まり続ける）。暫定で"
            f"{FEED_EC_CONCENTRATION_FACTOR_ASSUMED:.0f}倍と置いた"
        )

    osmotic = osmotic_potential_j_per_kg(root_ec)
    ratio = uptake_driving_force_ratio(
        FIELD_CAPACITY_POTENTIAL_J_PER_KG, root_ec)
    lost_mm = advice.transpiration_l_per_m2 * (1.0 - ratio)
    ece = soil_solution_to_saturated_extract(root_ec, FIELD_CAPACITY_WATER_CONTENT)
    response = salinity_response(ece)

    st.write(
        f"| | |\n|---|---|\n"
        f"| 給液EC | {feed_ec_shown:.2f} dS/m |\n"
        f"| 根圏EC（見込み） | {root_ec:.2f} dS/m（{factor_note}） |\n"
        f"| 浸透ポテンシャル | {osmotic:.0f} J/kg "
        f"（圃場容水量のマトリック {FIELD_CAPACITY_POTENTIAL_J_PER_KG} J/kg の "
        f"{osmotic / FIELD_CAPACITY_POTENTIAL_J_PER_KG:.0f} 倍） |\n"
        f"| 吸水の駆動力 | {ratio * 100:.1f}%（{(1 - ratio) * 100:.1f}% 減） |\n"
        f"| ECで失う蒸散 | {lost_mm:.2f} L/m²/日 |\n"
        f"| ECe（文献と比べる基準） | {ece:.2f} dS/m |\n"
        f"| 塩害による収量比 | {response.yield_ratio * 100:.1f}% |\n"
        f"| 糖度の変化 | {response.brix_change:+.2f} °Brix |\n"
    )
    st.caption(
        "★**十分に湿った土では、根が感じる水ポテンシャルはECで決まる。**"
        "浸透ポテンシャルはマトリックポテンシャルの12〜31倍ある。"
        "第9章の式9.20・9.22（含水率だけで吸水を決める）にはこの項が無い。"
    )
    st.caption(
        "★根圏ECは**実測で確かめていない**。土壌診断（年1回・作終わり）の"
        "3点しか突き合わせ先がなく、3作期のうち1作期は大きく外れた。"
        "EC計で排液を月1回測れば、ここが一気に締まる。"
    )

if feed_ec_shown > 0.0:
    ece_now = soil_solution_to_saturated_extract(
        feed_ec_shown * FEED_EC_CONCENTRATION_FACTOR_ASSUMED,
        FIELD_CAPACITY_WATER_CONTENT)
    if ece_now > SALINITY_YIELD_THRESHOLD_ECE:
        if target_date.month in (4, 5, 6):
            # 強光期。文献で「強い光 × 高EC で尻腐果」が報告されている
            st.error(
                f"**強光期に濃すぎる。**ECe の見込み {ece_now:.2f} dS/m が"
                f"しきい値 {SALINITY_YIELD_THRESHOLD_ECE} dS/m を超えている。"
                f"強い光と高ECが重なると尻腐果が出る（config 第11-8節④）。"
                f"4〜6月の帯の上限 {band_high:.2f} dS/m は、ここを譲らないための値。"
            )
        else:
            st.warning(
                f"ECe の見込み {ece_now:.2f} dS/m が塩害のしきい値 "
                f"{SALINITY_YIELD_THRESHOLD_ECE} dS/m を超えている。"
                f"収量を糖度に振り替えている状態。低日射期はこれが狙い"
                f"（生殖側へのsteering）だが、春に持ち込まないこと。"
            )

if target_date.month in (9, 10):
    st.warning(
        "**9〜10月は盲点。**流亡がほぼゼロで塩が出ていく先がなく、"
        "土も乾いている（含水率 0.26）ので根圏ECが年間で最高になる。"
        "吸水の駆動力の減りも最大（19%）で、水も最も届いていない。"
        "デルフィの指導は冬と春の話で、秋のことを言っていない。"
        "排液のECを測るまで判断を保留すること（README「段5」）。"
    )




# =============================================================================
# 8. 参考（たたむ）
# =============================================================================

st.divider()

with st.expander("なぜ光合成は当てにならないのか"):
    st.write(
        "**光ではなく CO₂ の通り道が頭打ちを作っている。**\n\n"
        "光応答の式は直角双曲線から非直角双曲線に直したので、"
        "光飽和の形はまともになった（PPFD 2000 での飽和度が 0.74 → 0.91）。\n\n"
        "ただし飽和光・25℃・400ppm での葉の純光合成は、"
        "Pmax をいくら上げても 26.7 μmol/(m²·s) で止まる。"
        "CO₂ の総コンダクタンス gc = 0.164 mol/(m²·s) が律速している。\n\n"
        "比較先の文献値（20〜28）はキュベット内の測定で、強制送風により"
        "境界層コンダクタンスが野外の5〜10倍ある。土俵が違う。\n\n"
        "直すには Michaelis 型の KC を Farquhar 型"
        "（Rubisco律速とRuBP再生律速の小さいほう、葉肉コンダクタンスを含む）に"
        "書き換える必要がある。**蒸散側には一切影響しない。**"
    )

with st.expander("この土のこと（シルト質壌土・実測のpF曲線から）"):
    fc = describe_soil_state(FIELD_CAPACITY_WATER_CONTENT)
    pwp_theta = WILTING_POINT_WATER_CONTENT
    st.write(
        f"- 圃場容水量 pF **{pf_from_potential(fc.potential_j_per_kg):.2f}**"
        f"（θ = {FIELD_CAPACITY_WATER_CONTENT:.3f}、空気率 "
        f"{fc.air_filled_porosity * 100:.1f}%）\n"
        f"- 永久しおれ点 pF **4.18**（θ = {pwp_theta:.3f}）\n"
        f"- 有効水分量 **{FIELD_CAPACITY_WATER_CONTENT - pwp_theta:.3f}**"
        f"　→ 根群域 {root_depth * 100:.0f} cm で "
        f"**{(FIELD_CAPACITY_WATER_CONTENT - pwp_theta) * root_depth * 1000:.0f} mm**\n\n"
        f"この土は圃場容水量でも空気率が {fc.air_filled_porosity * 100:.1f}% しかなく、"
        f"根の目安（10%以上）をわずかに下回る。水をやりすぎる余地は小さい。"
    )

with st.expander("快晴・曇天の日射はどう計算しているか"):
    st.write(
        f"太陽の位置は暦と緯度経度だけで決まるので、"
        f"センサーがなくても「その日、快晴ならどれだけ日射があるか」を"
        f"計算できる。式は日照予測アプリ（{SOLAR_SITE['LATITUDE_DEG']}°N, "
        f"{SOLAR_SITE['LONGITUDE_DEG']}°E, 標高 {SOLAR_SITE['ALTITUDE_M']:.0f} m）"
        f"と同じもので、生物環境物理学の基礎 第11章の式11.1〜11.13。\n\n"
        f"**大気透過率 τ** は、大気を垂直に1回通り抜けたときに残る割合。"
        f"既定値は日付から決まる快晴値（7月 0.57 ／ 1月 0.87）で、"
        f"夏に低いのは水蒸気が多いため。黄砂や花粉の日は 0.05〜0.15 下がる。"
        f"「日射の細かい設定」タブから動かせる。"
    )
    st.write(
        f"τ の式は**宇都宮気象台の実測から当てはめた**もの。"
        f"作業日誌の「日射量(宇都宮)」列 2251 日から晴れた上位15%（341日）を選び、"
        f"その日の実測を再現する τ を1日ずつ解いて調和関数を当てた。\n\n"
        f"　τ = 0.7185 + 0.1429·cos(2πJ/365) + 0.0400·sin(2πJ/365)\n\n"
        f"解けた τ は 0.57〜0.87 で、すべて物理的にありうる範囲に収まった。"
        f"日ごとのばらつきは標準偏差で 0.04 ほどある。"
    )
    st.write(
        f"**ハウス内センサーに直すときは、その日の透過率を掛ける。**"
        f"透過率も季節で動く（実測: 5月中旬 0.72 ／ 11月中旬 0.64）。"
        f"冬は太陽高度が低く、フィルムへの入射角が浅くなるぶん反射で失われる。"
        f"快晴の日だけで見ても同じ形が出るので、天気のせいではなく光学的なもの。\n\n"
        f"この日は **τ {tau:.3f} × 透過率 {transmittance_today:.3f}** で計算している。"
    )

with st.expander("「気象予報の全天日射量」と「実質日射」は何が違うのか"):
    st.write(
        f"**仕事が違う。片方は物理、片方は単位の取り決め。**\n\n"
        f"| | 計算 | この日の値 |\n|---|---|---|\n"
        f"| 気象予報の全天日射量 | センサー値 ÷ その日の透過率 "
        f"({transmittance_today:.3f}) | {forecast_outside_mj:.1f} MJ/m² |\n"
        f"| 実質日射 | センサー値 ÷ レシピ係数 ({recipe_coef:.2f}) × フィルム "
        f"| {advice.effective_radiation_mj:.1f} MJ/m² |\n\n"
        f"上は**本当のハウス外の日射**。気象予報と比べるならこちら。\n\n"
        f"下は**液肥混入機レシピと数字を合わせるためだけの値**で、"
        f"物理的に正しい必要がない。レシピが出す水の量は\n\n"
        f"　潅水量 ＝ 10MJあたり潅水量 × 面積 × 実質日射 ÷ 10\n\n"
        f"で、こちらも同じ係数 {recipe_coef:.2f} で割って"
        f"「10MJあたり潅水量」を作っているので、**分子と分母で打ち消し合う**。"
        f"だから係数が実測とずれていても、出る水は狙ったとおりになる。"
    )
    st.write(
        f"この日の2つの比は {advice.effective_radiation_mj / forecast_outside_mj:.2f} 倍。"
        f"実測の透過率は季節で 0.62〜0.72 と動くのに対し、"
        f"レシピ係数は年間固定なので、春は実質日射が本物より大きめ、"
        f"秋は小さめに出る。\n\n"
        f"**デルフィ指標（1.5〜3 L/10MJ・ハウス外基準）と比べるときだけ注意。**"
        f"春の 3.0 L/10MJ は、本当の外の日射に対しては 3.3 相当にあたる。"
    )

with st.expander("以前あった「較正係数 1.20」をなぜやめたのか"):
    st.write(
        "**一律の係数では直らない誤りだったから。**"
        "快晴の計算値が実測より低く出るのを 1.20 倍で埋めていたが、"
        "気象台の実測（快晴日341日）と比べると、"
        "ずれの向きが季節で逆だった。\n\n"
        "| 月 | 1月 | 3月 | 5月 | 9月 | 10月 |\n|---|---|---|---|---|---|\n"
        "| τ そのまま | 0.905 | 0.934 | 0.933 | 1.084 | 0.970 |\n"
        "| ×1.20 | 1.086 | 1.121 | 1.120 | **1.300** | 1.165 |\n\n"
        "冬は1割足りないが、8〜9月はすでに足りている。"
        "そこへ一律1.20を掛けたので、秋が3割も過大になっていた。"
    )
    st.write(
        "**1.20 の正体は、2つの誤りが同じ向きに重なったもの。**\n\n"
        "| | 倍率 |\n|---|---|\n"
        "| τ の振幅が足りない（0.100 → 実測 0.148） | 1.077 |\n"
        "| 透過率が実測より低い（0.65 → 実測 0.678） | 1.046 |\n"
        "| **積** | **1.127** |\n\n"
        "実際に使っていた 1.20 は、これより 6% 行きすぎていた。"
        "原因のほうを直したので係数は要らなくなり、"
        "月ごとのばらつきは幅 0.21 → **0.086** と 2.5 倍そろった。"
    )
    st.write(
        "**教訓: 合わない量を一律の係数で埋めようとしたら、まず疑う。**"
        "ずれが季節や条件で向きを変えるなら原因は複数あり、"
        "一律の係数はそれを隠すだけで直さない。"
    )

with st.expander("この見積りはどれくらい当たるか"):
    st.write(
        "実測242日（中央ハウス 2025年11月〜2026年6月）で、"
        "5分ごとの実測値を流した結果と突き合わせた成績。\n\n"
        "- 比の中央値 **0.991**\n"
        "- 相関係数 **0.984**\n"
        "- ±20%以内に収まる日 **78%**、±30%以内 **91%**\n"
        "- 平均絶対誤差 **0.22 L/m²/日**\n\n"
        "日射が 4 MJ/m² を下回る暗い日は当たりが悪く、1.2倍ほど多めに出る。"
    )
    st.write(
        "**いちばん効く前提は LAI。**"
        "葉1枚の面積 0.12 m² は暫定値なので、"
        "代表的な葉を5〜10枚測れば幅がぐっと縮む"
        "（複葉の面積 ≒ 葉長 × 最大幅 × 0.5〜0.6 で概算できる）。"
    )
    st.write(
        "**過去の潅水記録はモデルには使っていない。**"
        "蒸散量は物理式（エネルギー収支・気孔コンダクタンス・Beer則・"
        "Campbell 式9.20/9.22）だけで出している。"
        "実績は画面に並べて答え合わせに使うだけ。"
    )
