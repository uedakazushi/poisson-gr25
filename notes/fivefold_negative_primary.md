# 負斜線と負軸に共通する全準素分解

2026-12-12 / v0.62

[主原稿の証明](../papers/sections/fivefold-negative-primary.tex) の定理
`thm:fivefold-negative-primary`、系 `cor:fivefold-negative-primary-filtration`、
命題 `prop:fivefold-negative-primary-invariants` を参照する。

## 二つの軌道に共通する完成環

[開標本の負斜線](fivefold_pa_rays.md) S− と
[共通境界の負軸](fivefold_s45_boundary.md) の非零部分で、
H軌道の次元はそれぞれ13と14であるが、**全Poisson完成環は同型**である。
十四平滑因子を除くと、全準素分解は次のようになる。

```text
R = C[[t,x,y,z]]
q = (z², xz−P, yz−Q, x³−F, (x,y)^4)
s = (t,x,z)
A = R/(q ∩ s)
(P,Q,F)^T = M(t) (x²y,xy²,y³)^T
```

係数行列 M(t) は t=0 で正則な有理関数行列である。
[証明書](../certificates/fivefold_negative_primary.json) の
`cubic.relation_matrix` では変数 a が t を表す。初期値と導関数の第三列は

```text
M(0) = [ −5/9    5/24    0 ]       M'(0) e3 = [ −63/8   ]
       [ −5/36  −5/36    0 ]                   [ −143/36 ]
       [  4     −5/2     0 ]                   [  129/2  ]
```

加法型 Ga の準素商 R/q は B=C[[t]] 上自由階数10、第三S型の商 R/s は正則。
被約二枝の交叉の横断長は1である一方、**準素部分の通常交叉は C[[y]]/(y⁴)**
である。A は重複度11、Cohen–Macaulay型3。パラメータ t+y の商の
socle は x²y, xy², y⁴ を基底とする。

## 冪零部分と横断代数

A の nilradical N は R/q のイデアル (x,z,ty) に同型に写る。
各冪 N,N²,N³ は B 上自由階数9,6,3で、N⁴ は零である。
連続商には次の捩れが現れる。

```text
N/N²  ≅ B³ ⊕ (B/(t))²
N²/N³ ≅ B³ ⊕ B/(t) ⊕ B/(t²)
```

R/q を t=0 に制限した長さ10の代数の二不変量は
I(0)=−125/676, J(0)=0 であり、J'(0)=−16200/2197。
従ってこの準素部分の相対代数は境界に至るまで非自明に変化する。

## 証明の要点

- 既知の標準族 q(t) に v 倍の方向 E115−2(3t+1)E105/(3(t+1)²(3t−1)) を加える。v=0 と v=1 に二つの代表点を含み、t=0 で極を持つ共役を避けられる。
- S− での五法変数 x,y,z,t,v の重みは 1,1,2,0,−1。全残余イデアルに (x,y,z)⁴ を加えると、既知の全接錐から閉ファイバーの長さは10以下となる。[加法型の一般環](fivefold_qstar_negative_local.md)の長さ10と四乗零を用いると、この商は C[[v,t]] 上自由階数10となり、Ga 準素部分を正確に切り出す。
- その基底の最大重みは3である。従って積 xz,yz,x³ の係数は v に依らず、v=0 での重み3の残余三行から M(t) を決定できる。左三列の小行列式は原点で符号を除いて 5/171。第三S型のグラフを直線化する座標変換が Ga の準素イデアルを保つ。全環には埋込素がなく、第三S型の一般長は1である。
- v の重みは負である。各 t,x,y,z 単項式の指定重みに寄与する v 冪は高々一通りなので、斉次イデアルの一致を v=0 の完成から C[v][[t,x,y,z]] に戻せる。これにより非零軸へ移る。全環の決定には有限次数計算の安定性を仮定しない。

この結果は二曲線の**非零部分**が対象で、[b* 自身の全準素分解](fivefold_bstar_cone.md)には別の証明を用いる。p_a 自身の全準素分解は未決である。

## 再現

Python 3、SymPy、python-flint を用いる。リポジトリ直下で実行する。

```sh
python scripts/verify_fivefold_negative_primary.py --write
python scripts/verify_fivefold_negative_primary.py
```

[検証器](../scripts/verify_fivefold_negative_primary.py) は全126方向の分解、
有理係数行列、特殊点での型と不変量を再計算する。
通常照合だけの場合は二行目のみを用いる。
一般長、接錐との比較による自由性、準素イデアルの認識と軸への延長には原稿の証明を併用する。
形式証明器、外部査読、包括的な先行性確認は未実施。
