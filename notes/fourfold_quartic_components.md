# 四様体の四次三成分と巡回群固定部分

2026-12-07 / v0.19

## 確定した内容

全56方向のJacobiと全自己同型作用から、一般rank4の全成分D_A,D_B,D_Cを認証した。次元は8,8,9。G×Gmの開軌道を持ち、一般G同型は各々λ~−λ、一般安定化群は前二つがGm、最後がμ6。Gaussian、トーラス固定由来の四成分、既存のC2/C4と全て異なる。

証明は主原稿 `sec:fourfold-quartic-components`。全成分性は `thm:fourfold-three-quartic-components`、全固定idealは `prop:fourfold-mu6-fixed-chart`、一般同型は `prop:fourfold-quartic-generic-isomorphism`。

## 再開入力

Euler基底は [内在的四様体](intrinsic_fourfold.md) のもの。

```
betaA = Theta1 - Theta14/2 + Theta15 - Theta31 + Theta38
betaB = Theta1 - Theta14/2 + Theta15 - 3 Theta23 + 2 Theta31 + Theta38
betaC = Theta1 + Theta7 + Theta14 + Theta15 - Theta31 + Theta38 + 9 Theta49 + 9 Theta54
```

全接/G軌道/H軌道はA,Bが8/7/8、Cが9/8/9。chartの(1,2,3,4)でPfaffianは−60,126,−47。A/BのLie安定化はCh。hの正規化群に平行移動がなく、Theta23の二次係数の消失で両者を、定数部分の消失で既存C4を区別する。C9は次元で別。次数≤2は全群で保たれる閉条件である。

## 全μ6固定開部分

hの位数6の部分群の固定Euler添字は `[1,7,14,15,23,31,38,44,49,54]`。z1=1へ正規化し、自由座標を(a,b,c,d,e)=(z7,z14,z31,z38,z49)と取る。alpha=(c+d)(c−2d)として

```
z15=d, z23=−c−d, z44=alpha, z54=3alpha+ae
```

となり、全残余idealは次の五素idealの交わりに等しい。

| 素ideal | 次元 | 一般点の帰属 |
| --- | ---: | --- |
| (a,e,c+d,2b+d) | 1 | D_A |
| (a,e,c,d) | 1 | Gaussianの部分族 |
| (a,e,4c+d,4b−7d) | 1 | 既存C4 |
| (a,e,c−2d,2b+d) | 1 | D_B |
| (ae−9d²,c+d,b−d) | 2 | D_C |

両包含を全固定Jacobi idealと照合した。最後は複素数上でも既約な二次曲面錐、他は直線なので、固定開部分はスキームとして被約である。この五枝は、全quartic開部分の尽性ではない。

## 最高次数からの補助的な有限模型

Theta1点の全接次元は26。次数0,1,2,3,4の接方向は0,0,13,12,1である。z1=1の全30像を降次で多項式消去すると25変数・98式・次数≤7の全開模型となる。Gaussian自由15からの偏差10へ変換でき、平行移動四方向を除けば21変数になる。この模型の構成から上記の小さい固定部分を見いだしたが、全21変数の分解は得ていない。全入力を一括Gröbner計算するだけでは膨張するため、SL2表現と固定部分の候補を併用する。

この補助模型の大量展開・中間ログは保持しない。確定した成分の証明と検証器は、表示した三点と全μ6固定十空間から直接再現でき、補助模型に依存しない。

## 再現と未解決点

`python3 scripts/verify_fourfold_quartic_components.py`。Python、SymPy、python-flintと既存Euler/Schouten実装を使う。証明書生成と通常照合を実行した。別の検算でも三点の全Jacobi、全56方向、全G作用と成分分離を確認した。

一般rank2成分の被約尽性は [全分類](fourfold_rank_two_classification.md) で完了した。rank4には三次残余を持つ [10次元成分](fourfold_quartic_ten_component.md) があり、本節の四次三成分で尽くすとは主張しない。残余の全成分と境界軌道は [全22変数模型](fourfold_rank_four_local.md) と最高次数による分類で調べる。形式証明器・外部査読・包括的な先行性確認は未実施。
