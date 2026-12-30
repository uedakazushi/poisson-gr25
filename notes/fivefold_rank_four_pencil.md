# 五様体の階数四で一次中心をもつ場合

2026-12-30 / v0.112

生成次数 (1,2) の特異な超平面のうち、一次中心が根基射影の底にあり括弧が底に降りないときは [八変数の構成](fivefold_singular_pole.md) で尽きる。

## 超平面鉛筆

[論証と実現例](../papers/sections/fivefold-rank-four-pencil.tex)
では一般階数四で一次中心が二次元なら
$\dim \mathfrak a_\pi\ge 2$ を示し、等号の例を与えた。
ここで $\mathfrak a_\pi$ は一般葉に接する大域ベクトル場の空間で、
その各元が Poisson 構造を固定するという仮定はない。
これで $\mathfrak a_\pi=0$ の場合に超平面鉛筆を全て排除できる。

一次中心 $L$ の $S$ への射影が単射なら、鉛筆の実現可能性も決定した。
[旧座標](../papers/sections/fivefold-central-pair.tex)で
$(g,e),(g,e+a),(g,h),(g,h+a)$ が全代表で、
$(g,e+a)$ が上記の等号を実現する。
外積平方 $T=\beta^2$ をまず任意の四形式とみなせば、錐上の中心の
二次式を用いて、未知数三十五個に関する線形消去ができる。
残る条件には七次元での外積平方の支持と階数を使う。
鉛筆の $S$ への射影が非単射の場合は大域場の次元評価までであり、
個々の鉛筆の実現可能性や、鉛筆ごとの全構造の分類は含めない。

## 一つの滑らかな超平面上での階数降下

[論証と軌道の同定](../papers/sections/fivefold-rank-four-smooth.tex)
では $\mathfrak a_\pi=0$、一般階数四で滑らかな Poisson 超平面切断上で
階数が二以下に落ちる全点が既知の $A_{38,5}$ の開軌道をなすことを示した。
これは一次中心が一次元、生成元が滑らかな切断を定め、
錐のもう一つの中心生成元の次数が二の場合である。
非零倍率も群作用で吸収される。
Euler 延長の一意性から四様体の既存の分類に帰着し、
Jacobi の法方向の一次式と葉に接する大域場で候補を絞る。
一次中心が一次元で切断が特異な場合と、
滑らかで制限が一般階数四の場合はこの結論の対象外である。

## 再現

リポジトリ直下で既存の Python 環境と SymPy を用いる。

```sh
python3 scripts/verify_fivefold_rank_four_pencil.py
python3 scripts/verify_fivefold_rank_four_smooth.py
```

[鉛筆の検算](../scripts/verify_fivefold_rank_four_pencil.py)
は錐の大セルで全係数を取り、消去の階数、残余式のイデアルへの所属、
外積平方の表示、四例の実現を有理数上で確認する。
[滑らかな切断の検算](../scripts/verify_fivefold_rank_four_smooth.py)
は既存の四様体モデルと Euler 延長を用い、法方向の式の線形包、
接場の候補、最後の開軌道の Jacobi 微分の階数 $111$、
軌道次元 $15$ と葉への接性の判定写像の階数 $15$ を検算する。
