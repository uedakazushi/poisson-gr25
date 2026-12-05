# poisson-gr25

2026-12-06 / v0.5 + v0.6 復元研究ノート

## 最優先目標

**複素 Gr(2,5) 上の全正則 Poisson 構造を完全分類する。** 全構造を尽くすこと、正確な既約成分と一般元、特殊化・境界、PGL5による同型の条件を明らかにすることを最優先する。成分数の下界や特定の族の分類は中間成果であり、公表用編集よりも尽性の研究を優先する。現在の具体的な着手順序は [研究方針](00_research_plan.md) を参照。

## 現在の到達点

中断したv0.6の数学的内容を [復元研究ノート](notes/recovered-v06.md) に保存した。第26成分（25次元・一般階数4）の五パラメータ有理族、純部分の尽性（被約純W_+=C_+、被約純W_-=C_-∪D20）、19変数二次障害の素分解入力、純階数2の幾何と局所方程式を含む。前回の厳密検算の成功記録は回収済みだが、検証コード・所属証明書の完全復元、今回の再実行、主原稿への統合・組版は未了。従って認証済みの下界25を維持し、第26成分と純尽性は再認証待ちとして区別する。まず復元ノート§1–3の有限計算を再現し、確認後は残る混合94変数問題を最優先とする。

**全 Poisson 構造の完全分類は未完成。現在は25個の相異なる既約成分を明示し、全成分の尽性を94・42・38変数の三つの有限問題へ帰着した。** 固定最大トーラス不変部分と、12次元のHeisenberg全固定部分はスキームとして完全分類した。

最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex)。正本はこのリポジトリの main。

| 明示した既約成分 | 個数 | 次元 | 一般階数 | 一般の安定化Lie環の次元 | 一般軌道の商の次元 |
| --- | ---: | ---: | --- | ---: | ---: |
| 標準構造＋Cartan twist の G 飽和閉包 | 1 | 27 | 6 | 4 | 7 |
| 5次元 Plücker 線形系からの階数2成分 | 1 | 26 | 2 | 0 | 2 |
| 線形系成分のCauchy反転 | 1 | 26 | 6 | 0 | 2 |
| 二つの純126次元表現内のCG・楕円型成分 | 2 | 26 | 6 | 0 | 2 |
| Bring曲線からの混合成分 | 1 | 26 | 6 | 0 | 2 |
| 可換冪零安定化群を持つ混合成分 | 1 | 26 | 6 | 4 | 6 |
| 純20次元成分からの階数4混合成分 C_4 | 1 | 26 | 4 | 未決 | 未決 |
| 純20次元成分からの階数4混合成分 C_25,4 | 1 | 25 | 4 | 未決 | 未決 |
| 単矢印の r 型 | 4 | 25 | 6が3個、4が1個 | 3 | 4 |
| 二矢印の r 型 | 12 | 24 | 6が7個、4が5個 | 2 | 2 |

次元はスカラー倍を同一視しないアフィン Poisson スキームの次元。成分性は全252方向のJacobi線形化、二次障害による局所次元上界、整数・有限体の非零小行列式を用いて証明する。17個の r 型成分の相違は、一般安定化トーラスの中心化群と非零ウェイト支持の D5 軌道で判別する。

七つの26次元成分のうち四つは、線形系の錐とその反転、および二つの純Heisenberg不変五次曲線のG飽和として構成する。純二成分は順向き・逆向きのCremmer–Gervais点を通り、全次数5の多項式族がその全局変形を与える。各CG点は全Poissonスキームの滑らかな点で、そのZariski開近傍はG作用と三パラメータ族で覆われる。純二成分は、次数5の直線束からの楕円FO族とその転置族にも一致する。さらに、次数5のstable bundleからのFO族の閉包を、任意の正の階数についてすべて同定した。

| 束の階数 r の5を法とする剰余 | FO族の閉包 | 一般Poisson階数 |
|---:|---|---:|
| 1 | 純＋成分 C_+ | 6 |
| 2 | 反転Gaussian成分 C_ref | 6 |
| 3 | Gaussian成分 C_rat | 2 |
| 4 | 純−成分 C_- | 6 |

同定にはlevel 5付きの族のP¹への降下、H5固定スキームの完全分解、射影空間へのFO構造の自然性を用いる。逆球面twist T_O⁻¹による普遍拡張で束の階数を5増やしても、FO構造はG作用と非零スカラー倍を除いて保たれる。従って表は任意の正整数r（gcd(r,5)=1）に適用される。固定楕円曲線の明示パラメータ対応は残る課題である。

Bring成分は、種数4のBring曲線

\[
(w-2)(w-4)^2+4t^5(w-6)=0
\]

でパラメータ付けられる混合族から得た。これは次数15の完全線形系でHeisenberg固定空間の射影化へ埋め込まれる。この曲線はGaussian族の基底楕円曲線に非零2-torsionを付加したmodular curveでもある。一般点の安定化群はH5の25元、射影安定化群は50元。一般の射影Poisson構造の同型条件はパラメータが同じA5軌道に属することであり、粗商は B/A5≅P¹、Bからの一般次数は60である。

成分 C_nil は、純20次元成分の開軌道代表qと、その4次元可換冪零安定化Lie環aを用いた q+ρ(Λ²a) のG飽和閉包である。一般軌道次元20、一般安定化群の単位成分はG_a⁴、一般階数6。18変数の二次障害idealの次元が6以下であることを、30個の厳密なideal所属恒等式から証明する。

成分 C_4 は、同じqからの六パラメータ多項式族のG飽和閉包である。全パラメータについてJacobi恒等式と6次Pfaffianの消滅を整数係数で確認し、一般階数4を証明した。軌道込みの微分階数26と、指定標本の全Poisson接空間次元26から成分性を得る。この標本は滑らかで軌道次元22だが、一般軌道次元は未決。D20は C_nil と C_4 の両方に含まれる。

さらに、qからの五パラメータ二次族は、一般階数4の25次元成分 C_25,4 を与える。18変数の二次障害idealを局所化した次元上界5を19本の厳密な所属恒等式で証明し、被約成分の接錐の等次元性と合わせて成分性を得る。軌道次元22の点を持つため、既知の25次元r型四成分（全点の軌道次元21以下）と異なる。D20はこの成分にも含まれる。

**25は正確な総数ではなく、証明済みの下界。** 全成分の尽性は、混合部分の94変数idealと、純部分の42・38変数idealの最小素分解・包含判定へ帰着する。純二つの消去後idealは実際に生成済み（906式・1085式、最大次数6）。混合部分の完全展開と三つの最小素分解は未完了である。純部分の20次元成分 D20 は C_nil、C_4、C_25,4 に真に含まれ、全体の成分ではない。特殊軌道の同型と非被約構造も別に残る。

固定最大トーラス T の不変部分は、共通の A⁶ に沿って交わる **12個の A⁷ の被約和**であり、Cohen–Macaulay。12という数は全 Poisson スキームの成分数ではない。標準7次元族では階数2・4・6の軌跡と退化因子も明示した。

Heisenberg全固定スキームは、**12個の A³、4個の有理正規五次曲線の錐、1個の次数15・種数4のBring曲線の錐の被約和**で、計17成分を持つ。各素idealの交わりと23個のJacobi二次式のidealが一致することを有理数上で確認した。これは固定部分の完全分類であり、全Poisson成分の尽性とは異なる。

**各純126次元部分で、一般階数6のPoisson構造はすべて既知の C_± に属する。** この開部分は純Poissonスキームとして滑らかな26次元スキームであり、未知の純成分は一般階数4以下に限られる。最大重みへの退化と二つの模型の純接空間次元26から証明した。全Poissonスキームにおける滑らかさとは区別する。

また、射影空間 P⁴ への自然な射影がPoisson構造を保つこと、純二表現のJacobi条件の関係、最小twistからの因子分解可能な構造の分類を得た。純 W_- 内の20次元成分は一般階数4でGの開軌道を持つが、全Poissonスキームの既約成分ではない。

階数2成分は cone Gr(5,10) に同型。一般の葉は次数5 del Pezzo曲面から共通の反標準楕円曲線を除いたもの。標準成分との cycle 点では、その基底曲線が五角形に退化する。全階数2構造がこの成分に属するわけではない。

## 現行資料

- [研究方針](00_research_plan.md)：全分類の達成基準、優先課題、一般原則と保存許可。
- [公表用主原稿](papers/poisson-gr25.tex)：定理、証明、明示式、計算証明書の意味。
- [研究ノート](notes/research_notes.md)：障害、次の具体的な計算、本文外の有効な構成。
- [先行研究比較](notes/literature.md) と [BibTeX](papers/references.bib)：一次資料、定理の適用範囲、訂正情報。
- [再現手順と検証範囲](REPRODUCIBILITY.md)。
- [全トーラス不変部分の検証](scripts/verify_torus.py)、[基本四族の成分性の検証](scripts/verify_components.py)、[17成分と追加点の検証](scripts/verify_bd_components.py)。
- [基本四族の証明書](certificates/components.json)、[17成分と追加点の証明書](certificates/bd_components.json)。明示式・入力・小行列の添字・有理核関係を保存。
- [Heisenberg固定部分と四つの26次元成分](scripts/verify_heisenberg_families.py)、[CG全局変形](scripts/verify_cg_deformations.py)、[CGとHeisenbergの明示同定](scripts/verify_cg_heisenberg.py)。
- [Bring成分](scripts/verify_genus4_component.py)、[Heisenberg全固定部分](scripts/verify_heisenberg_decomposition.py)、[純部分の構造](scripts/verify_pure_structure.py)、[純20次元成分と混合変形](scripts/verify_pure_twenty.py)、[可換冪零安定化群の成分](scripts/verify_nilpotent_component.py)、[26次元・一般階数4の成分](scripts/verify_rank_four_component.py)、[25次元・一般階数4の成分](scripts/verify_rank_four_twenty_five.py)。
- [純部分と射影空間のノート](notes/pure_structure.md)。
- [楕円族とČech式](scripts/verify_elliptic_component.py)、[三つの局所問題](scripts/verify_borel_reduction.py)、[楕円幾何ノート](notes/elliptic_geometry.md)。各検証に対応するJSONを `certificates/` に置く。

標準＋Cartan族、Euler contraction・制限写像、楕円曲線からのFO構成は既知の入力。具体的な網羅性・成分性は本稿に証明を置くが、先行性の包括的な最終確認は未了。形式証明・外部査読は未実施。

## 再生成

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
python3 scripts/verify_bd_components.py
python3 scripts/verify_heisenberg_families.py
python3 scripts/verify_cg_deformations.py
python3 scripts/verify_cg_heisenberg.py
python3 scripts/verify_elliptic_component.py
python3 scripts/verify_borel_reduction.py
python3 scripts/verify_genus4_component.py
python3 scripts/verify_heisenberg_decomposition.py
python3 scripts/verify_pure_structure.py
python3 scripts/verify_pure_twenty.py
python3 scripts/verify_nilpotent_component.py
python3 scripts/verify_rank_four_component.py
python3 scripts/verify_rank_four_twenty_five.py
latexmk
```

Heisenberg全固定部分のideal一致の再検証にはSingular 4.4.1も用いる。詳細は再現手順を参照。

LuaLaTeX・latexmk・BibTeX・日本語フォントを含む TeX Live / MacTeX を使用する。出力は `build/poisson-gr25.pdf` と同じ場所の SyncTeX。PDFと組版中間物はGitで追跡しない。VS Codeではリポジトリ全体を開き、推奨のLaTeX Workshopレシピを使う。

研究全体の入口：[research-hub](https://github.com/uedakazushi/research-hub)。
