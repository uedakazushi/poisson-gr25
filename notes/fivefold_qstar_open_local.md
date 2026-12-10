# 開標本の五次初期障害と全局所次元15

2026-12-11 / v0.60

証明の正本は主原稿 `sec:fivefold-qstar-open-local`。全方向の入力と法基底は [開標本](fivefold_qstar_open.md)、計算は [検証器](../scripts/verify_fivefold_qstar_open_local.py) と [証明書](../certificates/fivefold_qstar_open_local.json) に置く。

## 確定したこと

- 全126方向から12軌道因子と104像方向を除く全法環を `A=C[[n0,...,n9]]/J` とする。全Kuranishi再帰を5次まで実行し、`Q[n]/m^6` 内で全残余idealを変数倍で閉じることで、5次以下の全初期関係を求めた。
- 必要同次ideal `K5` は次数2/3/4/5の14/12/5/9式で生成される。各次数の全初期部分の次元は14/126/546/1743、jet Hilbert関数は1,10,41,94,169,259。これは全初期idealの同定ではない。
- `V(K5)_red` の全支持は A3、A2、3次元quadric、A4の四つ。唯一の4次元支持は `n0=...=n5=0`。`n6*n8*n9` を反転するとideal自身がこの平面idealに一致するため、最高次元の次数は1。
- もし全法環が4次元なら、重複度1から唯一の最高被約形式枝は正則4次元になる。トーラス同変性と接平面から、N6方向の同変形式曲線を持つ。
- そのような曲線は全Euler重みと像消去の唯一性により有限次数6で止まり、normalは `n6=u,n3=alpha*u^2,n1=beta*u^4` のみ。全必要条件は `4beta+7alpha^2-4alpha+1=0, alpha(alpha-1)(2alpha-1)=0`。三曲線の全Jacobiを有限多項式として確認した。
- 三曲線のu=1での(T,G,H)は(15,13,13),(15,13,13),(16,13,13)。最後は全法3の二次障害が一式 `x2(x0-2x2)` なので全localdim≤15。非零uは同じG軌道である。
- excellence・完成の等次元性により、仮定した最高形式枝は16次元代数成分に属する。多項式曲線全体が同成分に入り、非零点の上界15に矛盾する。従って **p_oの全局所次元は15以下**。
- [Sp1帰属の検証器](../scripts/verify_fivefold_qstar_open_components.py) による実二族・正則15次元標本・全Euler共役から、p_oは既知第一Sp成分に属する。下界と合わせて **全局所次元は正確に15**。証明は `prop:fivefold-qstar-open-Sp-one`。
- [新14成分の検証器](../scripts/verify_fivefold_qstar_open_fourteen.py) により、p_oは相異なる二つの新14次元成分も通る。各成分は一般全完成環 C[[s1,...,s14,z]]/(z^2) を持ち、一般階数4で、q*も含む。nilradicalの支持の閉性と15/14次元の真正最小素の共存から、p_oの全局所環と完成環は非被約・非Cohen–Macaulay。

証明ラベルは `thm:fivefold-qstar-open-sharp-upper`、`prop:fivefold-qstar-open-fifth-cone`、`lem:fivefold-qstar-open-equivariant-curves`。
重複度1の正則性は全法環ではなく、その唯一の最高被約完備整域に適用する。有限Noether正規化、階数1、正規性による直接証明を本文に置く。

## 有用な障害と残る問題

二次錐の七A4は全枝ではない。5次必要idealでも一つのA4が残るが、同変曲線の尽性を加えると16次元枝の不存在が証明される。有限jetの安定性を全環の一致へ読み替える手法は用いていない。

全局所環のprimary構造と全枝帰属は未決である。三つの実曲線はN6という同じ接方向を持つ。接方向、形式局所型、安定化群の型だけでは大域帰属を決定できない。正確な成分帰属には全Euler共役や成分の閉条件を使う。

次は通過する15/14次元枝の全交叉・primary構造・nilradicalと正確なdepthを調べる。既知Sp1・トーラス型C^{0,T}_{15,n}・新14二成分が通ることを認証した。トーラス型の帰属は正切片Qの全正則15点・実有理曲線・全Euler共役とb_*からp_aへの収縮による。これら四つが全通過成分を尽くすとは主張しない。新14二成分の[通常定数交叉](fivefold_qstar_fourteen_constants.md)は全W0であり、相異なる13次元共通境界Σ13・Γ13を持つ。[非定数側の全交叉](fivefold_qstar_open_local_structure.md)はΓ13の開軌道でC[[13,u]]/(u²)、両被約成分の完成環は正則14次元、その被約和集合はA3型と決定した。全交叉の尽性とp_o・b_*での全Poisson準素構造は未決。[全境界群とSp1特殊軌道の全環](fivefold_qstar_boundary_groups.md)、[九法の六次必要ideal](fivefold_qstar_boundary_local.md)を次の入力とする。q*自身の次元範囲18〜22は、この別点の正確な局所次元15で置き換わらない。
