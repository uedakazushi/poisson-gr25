# 加法安定化成分の一般全完成環

2026-12-10 / v0.59

## 結論と所在

新成分 $C^{q,-}_{15}$ の一般全Poisson完成環を決定した。
主張と証明は `papers/sections/fivefold-qstar-negative-local.tex` の
`thm:fivefold-qstar-negative-local` と `prop:fivefold-qstar-negative-relative-ideal`。

十四軌道因子と実パラメータ $t$ を保持し、全環は

\[
\mathbb C[[s_1,\ldots,s_{14},t]][x,y,z]/(R_0,R_1,R_2,M_4),
\qquad \operatorname{wt}(x,y,z)=(1,1,2)
\]

となる。$M_4$ は全重み四単項式ideal、$R_i$ は $a=a_0+t$ に有理に依存する重み三式で、
$(xz,yz,x^3)$ を $(x^2y,xy^2,y^3)$ で解く三つの式である。
$a=2$ を含む非空開で成立する。[相対Artin変形](fivefold_ga_artin_variation.md) により、a=2を含む非空開では固定Artin環との積は存在しない。

| 不変量 | 一般全環の結果 |
| --- | --- |
| 被約支持 | 正則十五次元、一形式枝 |
| 接次元 | 18 |
| 幾何学的一般点の長さ・HS重複度 | 10 |
| 深さ・型 | 15・3 |
| CM / Gorenstein | CM / 非Gorenstein |
| 冪零根基 | $(x,y,z)$、四乗零、三乗非零 |
| 冪零連続商 | 各々被約基底上自由階数3 |
| 重みHilbert関数 | $(1,2,4,3)$ |
| 通常の横断Artin Hilbert関数 | $(1,3,3,3)$ |
| 埋込素 | この一般開では無し |

## 全環である理由

全126方向のJacobi微分は $\mathbb Q(a)$ 上で階数108。
全接空間は十四軌道方向、実族の速度一方向、正三法方向の直和であり、
零法方向を閉fiberへ切り落としていない。

標準族は固定 $H$ トーラスを持ち、正三法の重みは $(1,1,2)$。
相対同変消去の重み二障害は恒等的に零、重み三障害の全行空間は正確に三次元。
重み四の全九単項式を生成するunit minorは $a=2$ で認証する。
この「全単項式数と同じ階数」という下界は相対開近傍へ持ち上がる。

三次までの実Euler式 $q(a)+r_1+r_2+r_3$ は提案有限代数上で全Jacobiを満たす。
重み四以上は全単項式idealに入り、低重みは $\mathbb Q(a)$ 恒等式で消える。
これが逆包含を与える。有限jetの安定や単一閉fiberの長さだけから全環を推定していない。

## 再現

```bash
python scripts/verify_fivefold_qstar_negative_local.py
```

証明書は `certificates/fivefold_qstar_negative_local.json`。
既存mainの全Euler模型と全作用実装から再構成し、scratchの探索資料へ依存しない。
必要環境は既存のSymPyとpython-flint。
`--write` は証明書を再生成する。

## 次の課題と注意

一般全有限安定化群・表示族の全同型条件は未決。
相対Artin代数の判別式とtrace非零の開上の同型は[二つの有理不変量](fivefold_ga_artin_invariants.md)で完全に判定でき、除外特殊層は未決である。$a$ 依存が形式的に消せないことは、非零Kodaira–Spencer類と係数環の直線化により証明済みである。
特殊パラメータ $a=0,1,-1/3$ と $b_*$ へこの一般環を延長しない。
既存の閉非正切片の二重構造は、今回の一般全長さ十とは別対象である。
計算は標数零の厳密代数計算であり、形式証明器・外部査読による認証ではない。
