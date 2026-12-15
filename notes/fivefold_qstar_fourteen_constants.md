# 十四次元二成分の全定数交叉と共通十三次元境界

2026-12-14 / v0.66

証明の正本は主原稿 `sec:fivefold-qstar-fourteen-constants`。
成分の構成・相互分離・一般二重環は [十四次元二成分](fivefold_qstar_open_fourteen.md) を入力とする。

## 確定したこと

- 被約大域成分 `C14^(q,1),C14^(q,2)` の `W0=A10` との通常のscheme交叉は、両方とも **全W0**。
- 両成分はQ000を含む。[認証済み200成分](topics/fivefold.md)では、Q000通過が少なくとも152、全W0包含は正確に137である。
- 既知rank4の52成分の通常定数交叉は、W0が42個、Ξ8が3個（L/V/L′）、Ξ6が1個、Ω8が3個（E16第二・C17^q・[C18^Ω](fivefold_qstar_omega18.md)）、Fの十次超曲面が1個、[旧S型の六次超曲面](fivefold_brho_constants.md)が1個、[二次超曲面V(Δ)](fivefold_a3b_component.md)が1個。これは既知成分についての正確な一覧であり、未知成分の不存在は未証明。
- `Σ13=closure(G.W0)` と `Γ13=closure(H.(p_a+E115))` は新14二成分に共通する、相異なる二つの既約な余次元1境界。二成分の被約交叉は正確13次元で、少なくともこの二つの既約成分を持つ。[Γ13開軌道の全交叉](fivefold_qstar_open_local_structure.md)は正確C[[13,u]]/(u²)、横断長さ2。両被約成分はこの軌道上で正則14次元、被約和集合はA3型となる。他の交叉成分の不存在は未証明。
- `p_a,p_o` はΓ13に属するがΣ13には属さない。Σ13上では全H軌道次元≤10なのに対し、`p_a,p_o` では12となるため。`p_a+E115` の全T/G/H次元は22/13/13。[Sp1からの明示退化](fivefold_qstar_open_local_structure.md)によりΓ13は既知15次元Sp1成分にも含まれ、開軌道の全Poisson局所次元は正確15・非被約・非CMとなる。

## 有限証人と論理

両代表 `r1,r2` を同一点 `(a,b,c,d,e)=(0,0,1,0,0)` で評価する。
全原点安定化群の線形像Lの7方向と評価の5方向から10行12列行列を作る。
行は `ab,ac,ad,ae,bc,bd,be,cd,ce,de`、列は全Lie基底の番号
`0,4,8,9,12,13,14`、続いて評価微分 `a,b,c,d,e`。

| 代表 | 選択列（零始まり） | 非零行列式 |
| --- | --- | --- |
| r1 | 0,1,2,3,4,5,6,7,9,10 | 120 |
| r2 | 0,1,2,3,4,5,6,7,8,10 | 986175/512 |

有理数小行列式から評価写像の優越性が従う。`lem:fivefold-constant-evaluation-dominance` の実退化により全像が軌道閉包に入り、閉性からW0全体を含む。`lem:fivefold-constant-intersection-grading` により通常交叉の整性が従い、scheme等式を得る。全Poissonスキームのprimary厚みを被約とする主張ではない。

## 非定数の第二共通境界

既存の全直線 `Γ_j(1)+vL_j` は各C14成分に含まれる。`T(t)` の作用による

`T(t)^*(Γ_j(1)+β t^(-2) L_j)=Γ_j(t)+β D_j(t)`

は全Euler恒等式で、右辺は全二変数で多項式。D1,D2は主原稿に表示した有限多項式で、共に `D_j(0)=E115`。
従って全直線 `p_a+βE115` が両成分に含まれる。
`T(t)^*(p_a+E115)=p_a+t²E115` により非零部分は一つのH軌道であり、その次元は13。
全H作用の階数≤10という閉条件は全定数空間で成立するためΣ13にも成立する。
このためΓ13とΣ13は相異なり、p_oもΣ13の外にある。

境界の全局所Poisson環や全交叉idealをこの次元論から推論していない。

## 再現と確認範囲

```sh
python scripts/verify_fivefold_qstar_fourteen_constants.py
```

無指定は証明書照合、`--write` は再生成。
[検証器](../scripts/verify_fivefold_qstar_fourteen_constants.py) は全Euler模型から両代表を再構成し、内在的Jacobiと両評価行列を確認する。
SymPyの記号的行列に加え、疎多項式の直接微分・評価とFlint有理数行列式の別経路を全成分で照合する。
別担当のdense SymPy計算でも線形作用七列の符号差を除いて同じ小行列式を確認した。
二つの全退化曲面のEuler恒等式・二変数Jacobiと、共通標本の全126接階数・全G/H軌道を計算し、別担当のFlint計算でも22/13/13を確認した。
証明書は [fivefold_qstar_fourteen_constants.json](../certificates/fivefold_qstar_fourteen_constants.json)。
形式証明器・外部査読・包括的な新規性確認は未実施。

次の課題は、新二成分の全共通境界がΣ13とΓ13だけで尽くされるか、Γ13の小さい境界やp_o近傍での交叉・nilradical・primary構造を決めること。Γ13開軌道での交叉は[全正負切片と同変形式枝](fivefold_qstar_open_local_structure.md)から正確に決定済み。[全境界群・九法表現とSp1上の埋込二方向](fivefold_qstar_boundary_groups.md)、[六次必要ideal](fivefold_qstar_boundary_local.md)を入力とする。被約二成分の交叉環と全Poisson環を区別する。
