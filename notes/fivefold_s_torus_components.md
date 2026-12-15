# S=ker(bρ) を一般安定化群に持つ新たな二成分

2026-12-14 / v0.66

## 確定した結果

既存の C15_brho とは別に、同じ二次元トーラス S を一般連結G/H安定化群とする **二つの十五次元大域成分** C15_S1, C15_S2 を認証した。両者は一般に被約・正則、一般G/H軌道次元13/14。各々の通常定数交叉は全W0で、Q000とq*を含む。

原稿の系 cor:fivefold-fortytwo-components は、このノートの二成分と基礎40成分からなる部分集合を扱う。[P1を含む第三成分](fivefold_p1_complete_local.md)・[S4/S5](fivefold_s_fixed_decomposition.md)・[短根の成分](fivefold_ab_component.md) などを合わせた [認証済み200成分](topics/fivefold.md) の次元分布は 21,18×2,17×8,16×15,15×64,14×110 である。一般階数四の196成分中少なくとも180成分がq*を通り、全200成分のうちQ000を含むものは少なくとも152個、全W0を含むものは137個である。q*での形式枝数は少なくとも220である。

証明の正本は [fivefold-s-torus-components.tex](../papers/sections/fivefold-s-torus-components.tex)：`thm:fivefold-s-two-new-components`、`prop:fivefold-s-new-constant-intersections`、`cor:fivefold-fortytwo-components`。

## 構成と分離の要点

`kr≠0` の五パラメータEuler族 Θ(k,r,u,v,z) を主稿式 `eq:fivefold-s-new-family` に表示した。全Jacobi条件は正確に

`(r²−1) F=0`, `F=4kr²z+(u+v)²`。

- C15_S1 は r=1 の四パラメータ族のH飽和閉包。r=−1 は同じ成分を与える。
- C15_S2 は F=0、すなわち z=−(u+v)²/(4kr²) の四パラメータ族のH飽和閉包。
- 各族の標本で全接15・G13・H14、Hと族の実微分rank15を有理数上で確認したため、固定部分だけでなく全Poissonスキームの成分となる。

Sの根基文字は水平文字の一つと一致する。全正規化群はT3、根基方向のshear I+τE24、およびaとa^−1を交換するwで生成される。rは連結正規化群とPoisson倍率で固定、wで符号反転するので **r²は全正規化群不変**。従って r²=1 の族とF=0の一般族は異なる成分となる。旧C15_brhoの固定表示ではx43=x73=0、新二族ではx73=rk≠0であり、この条件も全正規化群が保つ。

この論証は一般安定化群の単位成分が正確にSであることを使う。任意の一般共役はSを正規化するので、全正規化群の不変量が成分の一般点を分離する。固定部分の複数成分や単一標本の非共役だけから大域成分数を加えていない。

旧S成分の六次定数評価式Ψは、二つの新標本でそれぞれ44125664、−62705648691/512となり、旧成分への非帰属を独立に確認する。

## 通常の定数交叉

二つの標本のL作用とチャート評価点を合わせた十行十二列の微分はrank10。
非零十次小行列式はそれぞれ `30011427019700000`、`1550811161315816925/512`。
全定数収縮と優越性により両成分は全W0を含む。被約成分のイデアルは全W0上で零なので、通常のscheme交叉もW0自身となる。

## 未解決の範囲

この二族だけでは全S固定部分を尽くさない。[全固定分解](fivefold_s_fixed_decomposition.md) で被約17成分・飽和8成分を決定し、[一般モジュライ](fivefold_s_torus_moduli.md) で六S型の一般全安定化群・G/H同型条件・商体を決定した。特殊層、境界の全局所環、中心・葉、五様体の全成分尽性は別課題である。P1の唯一の通過成分は第三成分S3と決定したため、本ノートのS1/S2はP1を含まない。この排除はP1全局所環の定理を用いる。

## 再現

```bash
python scripts/verify_fivefold_s_torus_components.py
```

Python3、SymPy、python-flintと既存全Euler模型を使う。対応する証明書は [fivefold_s_torus_components.json](../certificates/fivefold_s_torus_components.json)。全族Jacobi、全正規化群作用、全接・軌道・族微分、定数評価を厳密に照合する。本文の幾何学的議論、計算の実行、形式証明器による認証は区別する。形式証明器の認証や包括的新規性確認ではない。
