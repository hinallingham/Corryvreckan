# AnalysisFocusPoint

ビームテレスコープの集光点（フォーカス点）を解析するCorryvreckanモジュール。  
3台のMALTA検出器で再構成したStraightLineTrackを入力とし、4つの独立な手法で集光点のz座標を推定する。

---

## 目次

1. [物理的背景](#物理的背景)
2. [集光点の決定手法](#集光点の決定手法)
3. [configパラメータ](#configパラメータ)
4. [出力一覧](#出力一覧)
5. [使い方](#使い方)

---

## 物理的背景

ビームが理想的な集光点 `(x_f, y_f, z_f)` に収束する場合、各トラックは：

```
x(z) = x_f + tx · (z - z_f)
y(z) = y_f + ty · (z - z_f)
```

と表される。z=0での切片 `x0 = x_f - z_f · tx` より、`x0 vs tx` の位相空間プロット（`pX0vsTx`）は傾き `-z_f` の直線になる。

x方向とy方向の集光点z座標（`z_focus_x`、`z_focus_y`）は一般に独立であり、それぞれ別に決定する。

集光点でのビームサイズはゼロになるため、角度分布 `p(tx, ty)` のRMSを使えば任意のz断面でのビームサイズとフラックスが計算できる：

```
σ_x(z) = σ_tx · |z - z_focus_x|
σ_y(z) = σ_ty · |z - z_focus_y|
flux(z) = N / (2π · σ_x · σ_y)
```

---

## 集光点の決定手法

`focus_method` パラメータで4つの手法から選択できる。全手法は常に実行されLOGに結果が出力されるため、一致度で信頼性を評価できる。

### `manual`（デフォルト）

configに `z_focus_x`、`z_focus_y` を直接記入する。  
`pX0vsTx_`、`pY0vsTy_` のプロットを目視で読み取り、フィットした値を入力する。

```
x0 = -z_focus · tx + x_focus
```
の線形関係から、横軸に `tx`、縦軸に `x0` のプロット（`pX0vsTx`）を見て傾きを読む。

**向いている場面**: フィット結果を自分で確認したい場合

---

### `rms`

z軸をスキャンし、各z断面でのトラック位置のRMSが最小になるzを集光点とする。

全トラックの積算量（平均・分散）を保持し、解析的に計算する：

```
RMS_x²(z) = <x0²> + 2z·<x0·tx> + z²·<tx²> − (<x0> + z·<tx>)²
```

x方向とy方向で独立に最小値を探す。出力グラフ `gRMSxvsZ`、`gRMSyvsZ` の最小点が集光点。

**特徴**: 個別トラックを保存しないため軽量・高速

---

### `pair`

全トラックペア `(i, j)` について、x-z平面およびy-z平面への投影で直線の交点z座標を計算し、ヒストグラムのピークを集光点とする。

```
z_cross_x = (x0_j - x0_i) / (tx_i - tx_j)
z_cross_y = (y0_j - y0_i) / (ty_i - ty_j)
```

全ペアの `z_cross` をヒストグラム化（`hZcrossX`、`hZcrossY`）し、ピークビンのz座標を読む。x方向とy方向は独立に決定される。

**特徴**: ビームが真に1点に収束する場合にシャープなピークが立つ  
**注意**: ペア数は O(N²) のため `max_tracks_pair` で上限を設定する

---

### `density`

z軸をスキャンし、各z断面でのトラック位置を2Dヒストグラム（x-y）に積算する。密度ピーク（最大ビン）が最大になるzを集光点とする。

x・y両方を同時に見るため、集光点zはx・yで共通となる。  
最適zでのx-yマップは `hXYatFocus` に保存される。

**特徴**: ビームスポット形状も同時に確認できる  
**注意**: z_steps × N_tracks の処理が必要なため、他の手法より重い

---

## configパラメータ

```toml
[AnalysisFocusPoint]

# --- トラック選択 ---
chi2ndof_cut    = 3.0        # χ²/ndof カット（これを超えるトラックは除外）

# --- ヒストグラム範囲 ---
angle_range     = 0.01       # [rad] 角度軸の範囲（±angle_range）
position_range  = 10.0       # [mm]  位置軸の範囲（±position_range）

# --- 集光点（manual手法 / 他手法の初期値） ---
z_focus_x       = 1012.8     # [mm]  x方向集光点z座標（必須）
z_focus_y       = -705.3     # [mm]  y方向集光点z座標（必須）
x_focus         = 0.0        # [mm]  集光点x座標（フラックス計算には不使用）
y_focus         = 0.0        # [mm]  集光点y座標（フラックス計算には不使用）

# --- z走査範囲 ---
z_min           = -1200.0    # [mm]  走査範囲下限
z_max           =  1200.0    # [mm]  走査範囲上限
z_steps         = 500        # 走査分割数

# --- フラックス・ビームサイズプロットの表示制御 ---
focus_exclusion_mm = 50.0    # [mm]  集光点からこの距離以内はプロットしない（発散回避）
sigma_max_mm    = 0.0        # [mm]  sigma_r の上限（0=クリップなし）

# --- ペア法 ---
max_tracks_pair = 5000       # ペア法・密度法に使うトラック数の上限

# --- 手法選択 ---
focus_method    = "manual"   # manual / rms / pair / density
```

---

## 出力一覧

### 位相空間ヒストグラム（集光点の目視確認用）

| 名前 | 種類 | 説明 |
|------|------|------|
| `hX0vsTx` | TH2F | x₀ vs tx の2D相関。傾き = -z_focus_x |
| `hY0vsTy` | TH2F | y₀ vs ty の2D相関。傾き = -z_focus_y |
| `pX0vsTx` | TProfile | 各txビンでのx₀の平均。線形関係を確認 |
| `pY0vsTy` | TProfile | 各tyビンでのy₀の平均 |
| `hTxvsTy` | TH2F | 2D角度分布 p(tx, ty) |
| `hX0`, `hY0`, `hTx`, `hTy` | TH1F | 1D周辺分布 |

### z依存グラフ（選択手法の集光点を使用）

| 名前 | 種類 | 説明 |
|------|------|------|
| `gFluxVsZ` | TGraph | 単位面積あたりビームレート [tracks/mm²] vs z |
| `gSigmaXvsZ` | TGraph | ビームサイズ σ_x [mm] vs z |
| `gSigmaYvsZ` | TGraph | ビームサイズ σ_y [mm] vs z |
| `gSigmaRvsZ` | TGraph | σ_r = √(σ_x²+σ_y²) [mm] vs z |

### 集光点探索（全手法が常に実行される）

| 名前 | 手法 | 説明 |
|------|------|------|
| `gRMSxvsZ` | rms | RMS_x(z)。最小点 = z_focus_x |
| `gRMSyvsZ` | rms | RMS_y(z)。最小点 = z_focus_y |
| `hZcrossX` | pair | ペア交差z座標分布（x-z平面）。ピーク = z_focus_x |
| `hZcrossY` | pair | ペア交差z座標分布（y-z平面）。ピーク = z_focus_y |
| `gPeakDensityVsZ` | density | 各z断面でのx-y密度ピーク高さ。最大点 = z_focus |
| `hXYatFocus` | density | 最大密度z断面でのx-yビームスポットマップ |

---

## 使い方

### Step 1: まず `manual` で走査範囲を決める

```toml
[AnalysisFocusPoint]
focus_method  = "manual"
z_focus_x     = 0.0      # 仮の値
z_focus_y     = 0.0      # 仮の値
z_min         = -2000.0
z_max         =  2000.0
z_steps       = 400
```

`gRMSxvsZ`、`gRMSyvsZ`、`hZcrossX`、`hZcrossY`、`gPeakDensityVsZ` を見て集光点の大まかなzを確認する。

### Step 2: z範囲を絞って精度を上げる

```toml
z_min   = 800.0
z_max   = 1200.0
z_steps = 500
focus_exclusion_mm = 20.0
```

### Step 3: 手法を選択して確定する

LOGで全手法の出力を比較し、一致度が高い手法を選ぶ：

```
[manual]  z_fx = 1012.8 mm, z_fy = -705.3 mm
[rms]     z_fx = 1015.2 mm, z_fy = -703.1 mm
[pair]    z_fx = 1014.8 mm, z_fy = -704.0 mm
[density] z_f  = 1015.0 mm
```

```toml
focus_method = "rms"
```

### 各手法の選択指針

| 状況 | 推奨手法 |
|------|----------|
| 自分でフィットして値を把握したい | `manual` |
| 多数のトラックがあり統計が十分 | `rms` |
| 集光の鋭さを確認したい | `pair` |
| ビームスポット形状も同時に見たい | `density` |
