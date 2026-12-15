# 超平面の非零Poisson構造の全延長ファイバー

2026-12-15 / v0.100

## 結果の範囲

`Y=Z(ell)⊂Gr(2,5)`、`ell=p03+p14` を固定する。全核15変数 `K_Y≅Sym²V` を保持して、Cartan三パラメータ族の全パラメータと、既存のEuler分裂失敗例一つについて、延長ファイバーをスキームとして分類した。証明の正本は `papers/sections/linear-section-nonzero-fiber.tex`。

これは Y 上の指定した構造の分類である。別の族には [延長できない構造](sixfold_cut_criterion.md) が存在する。ファイバーの成分を[六様体の既知188成分](topics/sixfold.md)へ加算しない。具体的な帰結の先行性は未確認。

## Cartan族の完全なパラメータ層別

行列添字は0始まりとし、

`Ha=diag(1,0,0,−1,0)`, `Hb=diag(0,1,0,0,−1)`, `Hr=diag(1,1,−4,1,1)`、

`pi(a,b,c)=a rho(Ha)∧rho(Hb)+b rho(Ha)∧rho(Hr)+c rho(Hb)∧rho(Hr)`

を使う。三ベクトル場は Y の一点で独立なので、非零(a,b,c)の全てで beta=pi|Y は非零、一般Poisson階数2である。基準延長 pi に核 `k_Q=mu(Q,ell)` を加えて全延長を記述する。

`F_m=Spec C[t1,…,tm]/(t1,…,tm)²` と置く。`Lfat` は A1 に原点支持の2次元平方零加群を持つ

`Spec C[z,x,y]/(x²,xy,y²,zx,zy)`、

`Qfat` は二次曲面錐に頂点支持の1次元平方零加群を持つ

`Spec C[u,v,w,e]/(uw−v²,ue,ve,we,e²)`

である。`thm:linear-section-cartan-fibers` は次の表を与える。

| 射影パラメータ [a:b:c] | 全延長ファイバー | 被約台の次元 |
| --- | --- | ---: |
| 以下の九点以外 | F2（長さ3） | 0 |
| [1:0:0] | Lfat | 1 |
| [0:1:0], [0:0:1] | Qfat | 2 |
| [0:1:1], [0:1:−1] | F4（長さ5） | 0 |
| [±5:0:1], [±5:1:0] | F3（長さ4） | 0 |

スカラー倍はファイバーの同型を与えるためP²で記述できる。Cartan族の一般の非零 beta の幾何点としての延長はただ一つでも、全ファイバーは非被約である。正次元の場合の厚みは、基準延長piの点でのみ支持される。

## 全パラメータの74生成式

`prop:linear-section-cartan-ideal` は全 Jacobi ideal の一致を与える。対称行列QのVeronese idealのcanonical50二次式を用いる。四添字 a0≤b0≤c0≤d0 の標準対分けを `q_(a0,d0) q_(b0,c0)` とし、同じ多重集合の他の単項式からこれを引いた50式である。うち二式だけを

`q02*q23−q03*q22−10*b*q22`,

`q12*q24−q14*q22−10*c*q22`

へ変える。さらに以下の各座標へ右欄の二係数をそれぞれ掛けた24式を加える。

| 座標 | 係数 |
| --- | --- |
| q00, q33 | a, b |
| q11, q44 | a, c |
| q01, q34 | a, b+c |
| q04, q13 | a, b−c |
| q02 | b, a+5c |
| q23 | b, a−5c |
| q12 | c, a−5b |
| q24 | c, a+5b |

この全式が全係数Jacobi式と同じ74次元Q線形空間を張るため、全パラメータにわたってidealが一致する。24式から余分な座標を許す点は八点だけと分かる。bまたはcが非零なら、q03²=0と(q03+10b)q22=0、または対応するq14の式によりq22もideal内で消える。b=c=0だけはq22が自由に残る。これが全九例外点と通常点の尽性の証明であり、数値標本の推測ではない。

## Euler分裂失敗例の全ファイバー

`u=E13+E04`, `D=diag(0,4,0,0,−4)`, `pi=rho(u)∧rho(D)`、`beta=pi|Y` とする。`[D,u]=4u`、両ベクトル場はYを保ち、betaは非零。

`thm:linear-section-disconnected-fiber` により、全ファイバーは

`A1 ⊔ Qfat`

である。全係数式の線形包60次元から十の線形式を消し、`A=q00,d=q01,B=q02,Z=q14,C=q22` を残すと、全idealは

`(AC−B², AZ,BZ,CZ,Z², d(d+4),dB,dC,dZ)`。

d=−4ではB=C=Z=0、Aだけが自由。d=0ではQfatとなる。二枝は中国剰余定理で分離する。Qfatのnilradicalは(Z)、頂点でのみ支持される一次元平方零加群で、idealのprimary表示は

`(Z,AC−B²) ∩ (A,B,C,Z)²`。

全幾何点の分類と、原点の厚みまで含めた全ファイバーの分類を区別する例になる。制限写像の零ファイバー全点における非平坦性は、本文 `prop:linear-section-nonflat-zero` にある一般の斉次性の議論と組み合わせて得る。

## 再現と次の課題

```sh
python3 scripts/verify_linear_section_nonzero_fiber.py
```

通常実行は `certificates/linear_section_nonzero_fiber.json` と照合する。再生成時だけ `--write-certificate` を付ける。既存の全15核基底を検証器から再構成し、保存JSONの数値を数学的入力とはしない。Q上で普遍74式との両包含、全例外点の消去後二次式、非Cartan例の九式を検査する。証明書生成・通常照合ともPASS。形式証明器は未使用。

次はこれらのbetaのAut(Y)軌道、Poisson cohomologyとの比較、Cartan族の周囲の内在的変形に対する延長可能性を調べる。非被約なfiberだけから全射性・非全射性を決めず、全核を保った二次系を用いる。
