# 開標本の全安定化群とCasimir基底

2026-12-10 / v0.50

対象は [開標本](fivefold_qstar_open.md) の共役 `p_a=−E103+E85+E118−E121`。証明は主原稿 `sec:fivefold-qstar-open-groups`。元のp_oへは既存のSp4共役で移す。

## 確定した結果

- 全G安定化群は連結 `Ga²⋊Gm`。二つの可換冪零行列 `N=e0e1^∨−e4e3^∨`, `M=e0e3^∨` に対し、トーラス `diag(1,t²,t⁻¹,1,t⁻²)` の共役重みは `−2,0`。
- 全H安定化群は連結 `Ga²⋊Gm²`。忠実な射影トーラスは `D(a,b)=diag(a,a/b,1,1/(ab),1/a)`、倍率は `a²b`。Ga²への共役指標は `b,a²b`。
- 全群の尽性はLie核だけによらない。極大Gトーラス共役と射影重みの反転不能性で全中心化群へ還元し、全126 Euler係数で解く。ω保存代表の同一視 `(x,ρ)∼(−x,−ρ)` を取るとGの見かけの符号が消える。
- 非零スカラー倍は全てG同型。Casimir `h=(b+e²/2)/c` へのG作用は全アフィン群であり、有限fiberの射影閉包は相互にPoisson同型。無限遠memberは固定される。
- 十法方向の二トーラス重みと二冪零生成元の無限小作用を決定した。`N8` は二トーラスの重み0で、`p_a+τN8` は正確なPoisson直線。

## 再現と証明の範囲

```sh
python3 scripts/verify_fivefold_qstar_open_groups.py
```

[検証器](../scripts/verify_fivefold_qstar_open_groups.py) と [証明書](../certificates/fivefold_qstar_open_groups.json) は、全15/16 Lie方向、全126中心化群係数、群行列・倍率・法重みとCasimir作用を再計算する。生成 `--write` と通常照合を実施。全群の尽性と連結性には本文の代数群論の証明を併用する。Milne, *Algebraic Groups*, corrected reprint 2022, Theorem 17.10, p.355（[著者公開版](https://www.jmilne.org/math/Books/iAG2022.pdf)）の極大トーラス共役定理を2026-12-10に一次資料で確認した。

法重みではN5とN7が互いに逆の非零指標、N8が零指標を持つので、この二トーラスのどの一パラメータ部分群も全十法方向を厳密に正へ縮約できない。固定部分・法表現・正確な一パラメータ族のいずれも全Poisson局所環の代用にはならない。全局所枝と準素構造は [開標本ノート](fivefold_qstar_open.md) の現行状態に従う。
