# 四様体の全四次開部分：二元形式と21変数模型

2026-12-07 / v0.20

## 確定した到達点

証明の正本は [`papers/sections/fourfold-quartic-classification.tex`](../papers/sections/fourfold-quartic-classification.tex)、節 `sec:fourfold-quartic-classification`。四次開部分の全成分尽性は未完だが、全方向を保持した有限模型と一つの全fiberを得た。

- **全四次開のスキーム同型**：`Theta1` 係数非零部分は `Gm × A4 × X21`。最高係数と実際の平行移動4方向以外を除外していない。`X21` は三次残余8＋Gaussian定数3＋二次残余10の21変数、全98式で定義される。追加の非消失条件・Taylor切断はない。
- **最初の14式の構造**：三次残余は `X=Sym5⊕Sym1`、二次残余は `K=Sym6⊕Sym2`。二元五次 `P`、一次 `L`、六次 `A`、二次 `T` を用いて、全14式そのものが `(A,P)_2−240 A L−450 T P=0` と `(A,P)_3−160(A,L)_1−60(T,P)_1=0` の係数と同じidealを生成する。transvectantの規格化・座標変換は本文に明記した。
- **Gaussian と rank4 の区別**：この全模型では `K=0` と Gaussian が同値。既存の非Gaussian rank≤2の次数上界により、四次開のrank4部分は正確に `K≠0`。
- **六次純冪の全fiber**：`K=Theta7` 固定fiberは正確に `A3 × Spec C[epsilon]/(epsilon²)`。被約全体は `L6` に入る。四次rank4開において、`C10,4` に属することと `T=0` かつ `A` が非零六次純冪であることは同値。

固定 `K` fiber の双数構造を、全Poissonの一般横断長さと混同しない。C10の全一般横断長さ4は [十次元成分のノート](fourfold_quartic_ten_component.md) にある別の結果。

## 全有限模型を再構成する入力

全Jacobi二次式128本の係数次数5/4/3/2/1/0別の個数は `8/30/40/30/16/4`。`[Theta1,−]` の二次21・一次16・定数6方向に対する階数は `8/16/6`。全三次12方向では零である。

最高係数を1とし、三次の `Theta12,Theta3,Theta4,Theta6` 係数を一意な平行移動で消す。残る添字は

`[0,2,11,13,21,26,27,28]`。

その係数を `x0,...,x7` とする。Gaussian基準の三切断は

`A0=Q0−x4*a+x5*b−x6*d+x7*c+c0`,

`A1=Q1−x2*b−x3*c+c1`,

`A2=Q2+x0*a+x1*b+c2`。

二次項をこのGaussian基準の二次項＋`K` と書く。`K` の10列は本文の式 `eq:fourfold-quartic-K-basis` と検証器が正本である。一次残余・定数残余は、それぞれ16本・6本の定数係数線形方程式で一意に解ける。残る式は係数次数4/3/2/1/0ごとに `14/34/30/16/4`。重み `wt(x)=1`, `wt(c)=wt(y)=2` に対し、式の重みは `3/4/5/6/7`。

この構成は三次12係数の全てをGaussian chartが覆うことも示す。従って三次係数だけへの消去idealは零であり、三次のみを分類してrank4の尽性を結論する方針は進まない。二次残余 `K≠0` と三次残余の相互条件を使う。

## 閉じた六次純冪の層

`K=Theta7` とすると全14上位式は

`x4=x6=x7=0`, `x3=−2*x5`

を与える。`w=x5` と書いた残りの式のidealは、正確に `(c0,c1,c2,w²)`。既に次の4式がこのidealを生成する。

`2*c2`, `2*c0−2*w²`, `−c1`, `22*c0−2*w²`。

全下位式は同じidealへ入り、残る被約正規形は

`Theta1+x0*Theta0+x1*Theta2+x2*Theta11+(1+x0*x2)*Theta7`。

二次残余Kは平行移動で変わらずSL2同変である。非零六次純冪はSL2でTheta7へ移せるので、この層を全てC10へ同定できる。逆向きは、L6の最高係数1の元で `K=(F−BE−CD)*Theta7` となることと純冪錐の閉性から従う。

## 次の着手先

1. `K≠0` のうち、`Sym6` 成分が純冪でないか、`Sym2` 成分が非零である層を解く。最初の14式は `X×K→Sym7⊕Sym5` という双線形写像なので、Kを固定した三次核から小切片を選べる。
2. `A=0,T≠0` では上位式から `P=0`。残る一次二元形式LとGaussian定数3方向を下位式で解く。上位式だけでLを零とみなさない。
3. `X=0` の全even切片はGaussian定数3＋K10の13変数。全式を小行列式や二元形式の共変量へ書き直し、既知四次四成分の閉包と照合する。一般点で三次核が零でも、特殊Kで生じる別成分を排除しない。

全even切片の素分解は完了していない。大きい中間出力は保存・主張根拠に用いず、全21模型から再生成する。

## 再現

```bash
python3 scripts/verify_fourfold_quartic_classification.py
python3 scripts/verify_fourfold_quartic_classification.py --export-singular /tmp/quartic_full.sing
```

依存は既存のSymPy・python-flint。通常検証にSingularは不要。検証器は全Euler係数から各消去を再構成し、14式の有理線形包の一致、表現の三Lie作用、六次純冪fiberのideal自体の一致まで確認する。巨大な展開式やCASの素分解結果を保存入力にしていない。公表上の新規性調査、形式証明器による検証、全四次rank4成分の尽性は未完。
