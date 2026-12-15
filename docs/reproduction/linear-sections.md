# 線形切断・延長問題の再現手順

2026-12-15 / v0.94

## 七つの延長と三十の孤立延長の帰属

~~~sh
python scripts/verify_sixfold_plane_seven.py
python scripts/verify_sixfold_plane_regular.py
~~~

[七点](../../notes/sixfold_plane_seven.md) で全接空間、障害、安定化 Lie 代数、Pfaffian を調べる。[三十点](../../notes/sixfold_plane_regular.md) では重み空間の列挙と同型の比較を行い、二十七成分を得る。検証器は既存の切断の証明書を入力として用いる。これらの点が通る全スキームの成分の一意性、有限群、他の成分との分離は各節の証明と併せて確認する。

## 第90平面の十五開軌道と六様体での変形

    python scripts/verify_sixfold_plane_open.py
    python scripts/verify_sixfold_plane_rigid.py

上から順に --write 付きで再生成し、通常実行で照合する。[全延長の証明書](../../certificates/sixfold_plane_open.json) は十五点の補正空間、二変数の Jacobi イデアル、各延長の安定化群と Poisson 超平面の計算を含む。これを入力とする [全法方向の検査](../../certificates/sixfold_plane_rigid.json) は六様体上の全252方向での接次元、補うべき直線、Pfaffian、安定化群の無限小作用と随伴表現の跡を扱う。稠密な表示間の重複判定は [本文](../../papers/sections/sixfold-plane-rigid.tex) を参照。

## 第86・87平面の追加二軌道

    python scripts/verify_fivefold_plane_upper.py
    python scripts/verify_sixfold_plane_upper.py

上から順に通常実行で照合する。再生成には各行に --write を付ける。[九つの開軌道からの延長](../../notes/sixfold_plane_upper.md) のうち追加の二点の補正空間、全 Jacobi イデアル、各延長の Poisson 超平面を確認する。

## 第86・87平面の七つの開軌道

    python scripts/verify_sixfold_plane_lower.py

[五様体の代表点](../../certificates/fivefold_plane_lower.json) と全延長の線形条件を使い、SymPy で自己括弧の標準基底、Pfaffian、安定化 Lie 代数、Poisson 超平面の係数行列の核を [証明書](../../certificates/sixfold_plane_lower.json) と照合する。再生成時は --write を付ける。[結論と適用範囲](../../notes/sixfold_plane_lower.md) を参照。

## 滑らかな超平面成分への制限

    python scripts/verify_sixfold_smooth_residue.py

[像閉包の八成分](../../notes/sixfold_smooth_residue.md) に用いた全因子の滑らかな超平面の選択、制限の全パラメータでの同定、第十三軸の延長イデアルを照合する。既存のトーラス分類の証明書を使う。--write で再生成する。

## 四様体からの直接延長と中間の五様体への延長

    python scripts/verify_fourfold_cut_extension.py

[三十三成分の一般点と二十三の稠密軌道の全ファイバー](../../notes/fourfold_cut_extension.md) を検証する。SymPy と python-flint を使い、--write を付けて再生成する。

[再現手順の入口](../../REPRODUCIBILITY.md) に環境、通常照合と証明書生成、今回の確認範囲を記す。以下の計算・独立監査の記述は現行資産に対する既存の確認状態であり、v0.35で全検証器を再実行したという意味ではない。コマンドはリポジトリ直下で実行する。

[課題別ノート](../../notes/topics/extensions.md) と [線形切断のノート](../../notes/linear_sections.md) を参照する。Eulerによる線形分裂、全核を許すPoisson延長、内在的分類は別の問題である。四様体の特殊点の全分類は未決。五様体の非延長性と規格化102グラフの判定は [切断の検証](../../notes/sixfold_cut_criterion.md) を参照する。

## 通常照合のコマンド

着手課題に必要な検証器を選ぶ。これは一括実行を必須とする順序ではない。

```sh
python3 scripts/verify_sixfold_cut_criterion.py
python3 scripts/verify_linear_section_restriction.py
python3 scripts/verify_v5_reduced_union.py
python3 scripts/verify_linear_section_codim2_zero.py --singular Singular
python3 scripts/verify_linear_section_nonzero_fiber.py
python3 scripts/verify_linear_section_v5_families.py
```

## 線形切断の全延長とV5の非被約性

`verify_linear_section_restriction.py` は全252方向から標準五様体・四様体の接性条件をQ上で構成し、接空間141/91、制限核15/35、Euler制限階数126/56を検証する。Bottの全重み・Weyl次元、核とJacobi標的の公式も再生成する。全核の基底を保持し、Euler延長の非零Jacobiと、別のPoisson延長への核補正を全多項式恒等式として確認する。五様体の零fiberでは全15核方向のJacobi二次式と対称5×5行列の2×2 minorsが同じ50次元空間を張ることを双方向のQ上の包含で確認する。これは零fiberの全schemeのideal一致である。固定超平面の群による三軌道分類は、rank4交代形式の固定群の推移性を使う本文の幾何的証明による。

`verify_v5_reduced_union.py` はPython標準ライブラリだけで、35 Plücker二次式の独立性、MayanskiyのAff平面への制限階数6、六式の非零小行列式、根基の二次部分30次元を確認する。この検証器単独ではJacobi標的23次元という上界を一次文献から用い、二次冪零元の下界7を得る。下記の全係数計算を合わせると正確7となる。全Jacobi idealの分解・全nilradical・原点以外の非被約性を計算したものではない。

両方とも証明書生成と通常照合を実行してPASS。Euler・Bott–Koszul・V5の証明を点検し、四様体の反例は別のSymPy行列式実装でも接性・同一制限・非零Jacobiを確認した。形式証明器は使っていない。通常実行は同名の `certificates/*.json` との照合であり、再生成時だけ `--write-certificate` を付ける。


## 全延長ファイバーとV5の同変障害

下表の三検証器は証明書生成・通常照合を実行し、いずれもPASSした。通常照合でも全係数を再構成して計算し、結論の記録だけを読むものではない。SymPy 1.14.0、python-flint 0.9.0を使用する。

| 検証器 | 確認する正確な主張 |
| --- | --- |
| `verify_linear_section_codim2_zero.py` | 全35核基底から304次元のJacobi二次式を構成。追加五座標の全15積のideal所属、30変数商の224二次式を確認。Segre–Veronese素idealと交差族の素idealの交わりにJacobi idealが含まれ、逆向きは全nilradical生成元の全二積が元のidealに入ることを検証。交差族の指定座標での飽和の両包含・有理四パラメータ表示・次元も確認。全nilradical四乗零は本文の二段階の平方零論証による。指定二点で全接次元6/7、商接次元6/4、交差族のrank4、固定Yの群のLie次元8と交差族の軌道次元4を検証 |
| `verify_linear_section_nonzero_fiber.py` | 全15核を保ったCartan三パラメータ族の全Jacobi係数包と普遍74式との両包含をQ上で確認。九例外点を全て含む分類は係数表と本文の消去を併用。非Cartan例では10線形消去後の全9式とのideal一致を確認し、中国剰余定理で非連結fiberを得る |
| `verify_linear_section_v5_families.py` | Euler像の全Jacobi idealと35 Plücker二次式の両包含、内在的Jacobiの正確23次元、二sectionの差rank3。全ambient方向から核60を再構成し、同変補正の最高重み空間1/3/3と全七パラメータを保持。被約和の30二次式を法とした必要式の係数包は全36次元で1を含む。短い四線形＋一二次の矛盾も確認 |

余次元2の検証にはSingularを使う。`--singular /path/to/Singular` で実行ファイルを指定でき、確認済みの実行版は4.4.1。必要な `elim.lib` を含む標準配布を用意する。再生成可能なGröbner基底や中間出力は追跡せず、生成コード、入力ideal、基底選択、ハッシュと検証結果をJSONへ保持する。素性は本文のSegre–Veronese表示と飽和有理chartの証明を併用し、次元だけから推論しない。

独立な有理数監査では、余次元2の35基底の値と偏微分を直接評価して440行のJacobi行列を作り、階数304と追加五座標の全15積の所属を再確認した。評価行は全係数式の線形結合なので、この所属は大域ideal所属の証明を支える。全fiberの一様次元上界、零点での形式的非滑らかさ、超平面零fiber全点での非平坦性の論理も独立点検した。

V5の独立監査では、KoszulとClebsch–Gordanによる表現分解、同変分裂の七方向の完備性、被約標的の二次idealの取り方、局所sectionの微分への移行を点検した。五つの必要式の係数・非零値を照合し、証明書のunit identityをPythonのFractionだけで再合計して定数1を確認した。余次元2の交差族の素性は、f飽和・局所化の自由四座標・二根による漸化式解の三段階を別途点検した。余次元2の四次元成分について、開軌道上の同変冪零加群の局所自由性、完成環の連続分裂、接次元差3から一般重複度4を得る論理も独立点検した。これらは形式証明器による検証ではない。
