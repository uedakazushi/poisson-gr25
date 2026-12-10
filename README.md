# poisson-gr25

本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。個々の論文の著者欄は未確定です。

**次数5 del Pezzo 四・五・六様体の正則Poisson構造の分類**

2026-12-10 / v0.58

研究を再開するときは、まず [現行研究方針](00_research_plan.md) と [作業・保存指示](AGENTS.md) を読み、着手する課題だけを下表から開く。
正本はこのリポジトリの **main**。本文と証明を持つ主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex) である。

## 現在の到達点と再開先

| 対象 | 確定している範囲 | 残る核心・課題別の入口 |
| --- | --- | --- |
| 四様体 | 全Poisson空間の**被約成分は正確33個**。一般階数2が4個、階数4が29個 | 全スキームの厚み、交叉、特殊軌道。[四様体](notes/topics/fourfold.md) |
| 五様体 | 少なくとも45全成分（21,17×3,16×7,15×32,14×2）。既知rank4の44成分は全てq*を通る。新17成分と四pencilの全帰属を認証。q*の全33法137式・局所次元17〜24、非空22変数開。rank4の全44成分の定数交叉を決定 | **全33相対模型の準素分解と未知成分の捕捉**。[五様体](notes/topics/fivefold.md)・[q*の全模型](notes/fivefold_qstar_local.md) |
| 六様体 Gr(2,5) | 相異なる全成分を**少なくとも33個**認証。純部分の被約尽性は決定 | 混合全成分の尽性、q30の全局所環、特殊層。[六様体](notes/topics/sixfold.md) |
| 制限・延長 | 全双ベクトルのEuler線形分裂、曲面のPoisson section、V5の全幾何点延長など | 四・五様体の全Poisson延長可能性等。[制限・延長](notes/topics/extensions.md) |

五・六様体の成分数は下界であり、完全分類は未証明である。一方、**S=ker(bρ)固定部分の被約成分は正確17個（4次元9個・5次元8個）**と決定した。そのH飽和閉包は、旧 `C^{bρ}_{15}` と `C^{S,1}_{15},…,C^{S,5}_{15}`、既知 `Z0,Z1` の正確8成分で尽くされる。[全S固定分解](notes/fivefold_s_fixed_decomposition.md) は、全39二次式・明示17素ideal・全126方向の局所認証を備える。

新 `C^{S,4}_{15}` は一般全完成環 `C[[s1,…,s15,ε]]/(ε²)` を持ち、`C^{S,5}_{15}` は一般正則十五次元である。両者を加えて全成分下界45、一般階数4の44成分がq*を通る。認証45成分内のQ000包含41・全W0包含36は正確である。[六S型の一般同型・全群・商体](notes/fivefold_s_torus_moduli.md) も決定した。一般H商は全て有理曲線だが、特殊軌道・成分境界は別課題である。

六S型を結ぶ五つの14次元交叉軌道の**全126方向の完成環**を決定した。[旧型/S2・S1/S2](notes/fivefold_s_pair_local.md) は `C[[14,x,y]]/(xy)`、[S3/S4・S4/S5](notes/fivefold_s_intersections.md) は `C[[14,r,z]]/(rz²)`、[S2/S4](notes/fivefold_s24_local.md) は `C[[14,r,z,j]]/(jr,jz,z²)` である。最後だけCM型2・非Gorensteinとなり、二重成分の接続方法の違いが現れる。各指定非零層の全通過成分・全準素分解・通常交叉を確定した。S4の `t=1,a≠0` でも全二重環が成立する。零パラメータの全非被約局所環と表示族外の境界は残る。

**P1の全局所問題は解決した。** 実際の有理Poisson曲線により `P1∈C^{S,3}_{15}` を示し、全完成環を `C[[s1,…,s14,u,v]]/(uv,v²)` と決定した。被約部分は正則十五次元で、通過する大域成分はこの一つだけである。平方零nilradicalは十四次元H軌道上に支持される。旧 `C^{bρ}_{15}` への非帰属は維持されるが、S型全体からの排除ではない。[閉条件による分離](notes/fivefold_p1_component_exclusions.md) と、非線形な実曲線による解決を区別する。

旧 `C^{bρ}_{15}` の [通常定数交叉・全正規化・導手](notes/fivefold_brho_constants.md) は、整な六次超曲面 `Ψ=p0 p4²−p1 p3 p4+p2 p3²=0`、導手 `(p3,p4)` である。この成分はq*で少なくとも二つの十五次元形式枝を持つ。新五S成分もq*を通るので、全Poisson完成環の形式成分数は少なくとも45となる。大域成分の個数と形式枝の個数を同一視しない。

**b*の全被約枝と通過成分は正確に六つで尽くされる。** 十五次元のSp1・Torus・Ga・S3の四枝と十四次元の二枝であり、各被約大域成分の完成全体が対応する一つの正則枝になる。全環の次元15・接次元22・Hilbert–Samuel重複度13、非被約・非CM性を得た。全接錐の被約台は四つの既知接平面であり、第五の必要平面は現れない。全15組の通常交叉も決定した。S4/S5はb*を含まない。p_a/p_oの通過成分は引き続き下界六つであり、ここへ尽性を移さない。 [全枝の尽性](notes/fivefold_s45_boundary.md) と [軸の一意性](notes/fivefold_bstar_branches.md) に証明を置く。

負軸の非零点Q_−(0,c)では、全四法の五次初期関係が与える重複度上界11と、実在するGa/S3の一般長10+1が一致する。このため全接錐を決定でき、全環は次元15・接次元18・CM・重複度11・埋込素なしとなる。被約全環は十四平滑因子とnodeの積、nilは四乗零で、横断nilの冪の自由階数は9,6,3である。全非被約準素生成元は未決である。

Ga型の一般全環は正則十五次元基底上自由階数10、CM型3、nil四乗零である。a=2を含む非空開でKodaira–Spencer類が非零であり、重み付き8変換の階数7にパラメータ微分を加えると8になる。全30非斉次変換を許す独立確認でも階数12から13へ上がる。基底とnilの座標を混ぜる抽象的同型も含め、固定Artin環との積は存在しない。全パラメータの代数同型分類は未決である。 [相対Artin代数](notes/fivefold_ga_artin_variation.md) を参照する。

S4の零パラメータpencil q_t=Q4(t,0), t∈P1では、全G/H同型がt↔1/tで尽くされ、両有理商体はC(t+1/t)となる。全安定化群と全126接階数を決定し、一般接22から跳ぶ点は正確12点、商上7値である。H飽和閉包は13次元でb*を含まない。接共鳴のFitting重数を全Poisson環の準素重数とは解釈しない。全完成環の準素構造は未決である。 [零pencil](notes/fivefold_s_zero_boundary.md) を参照する。

q*の全完成環は九平滑因子と全33法137式で表示済みであり、局所次元17〜24、非被約・非Cohen–Macaulayである。[全相対模型](notes/fivefold_qstar_local.md) の準素分解と、未知成分を含めた共通点への捕捉が全分類の核心である。個別成分の一般元・同型・群・中心・葉、既知の全局所環と反例は [五様体ノート](notes/topics/fivefold.md) から参照する。

## 資料の役割

| 資料 | 読む目的 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 目標、優先順位、次の具体的な作業、一般原則・保存許可 |
| [notes/research_notes.md](notes/research_notes.md) | 課題別ノート・文献・共通方法への横断案内 |
| [notes/intrinsic_classification.md](notes/intrinsic_classification.md) | 内在的分類の共通方法と、使ってはいけない推論 |
| [papers/README.md](papers/README.md) | 主原稿の構成と各部の読む順序 |
| [papers/poisson-gr25.tex](papers/poisson-gr25.tex) | 数学的主張と証明の正本 |
| [notes/literature.md](notes/literature.md)・[文献情報](papers/references.bib) | 一次資料、参照箇所、既知結果との比較、未確認点 |
| [REPRODUCIBILITY.md](REPRODUCIBILITY.md) | 必要な環境、検証器の実行方法、実際に確認した範囲 |
| [scripts/](scripts/)・[certificates/](certificates/) | 再生成・照合するコードと必要な計算証明書 |

原稿の全通読や、全検証器の一括実行を再開の前提にしない。
詳しい計算手順は [四様体](docs/reproduction/fourfold.md)、[五様体](docs/reproduction/fivefold.md)、[六様体](docs/reproduction/sixfold.md)、[制限・延長](docs/reproduction/linear-sections.md) に分けている。

## 組版と確認状態

日本語LuaLaTeX原稿を、リポジトリ直下から組版する。

```sh
latexmk
```

出力は `build/poisson-gr25.pdf` と同じ場所のSyncTeX。
必要な環境と並行実行時のキャッシュ分離は [再現手順](REPRODUCIBILITY.md) を参照する。
`.latexmkrc` と `.vscode/` はLaTeX Workshopにも対応する。

現行の重点成果は [b*の全六枝と負軸の全接錐](notes/fivefold_s45_boundary.md)、[Ga型の非自明なArtin変形](notes/fivefold_ga_artin_variation.md)、[零pencilの全群と共鳴](notes/fivefold_s_zero_boundary.md)。次はq*の全33相対模型と未知成分捕捉を優先し、b*の全非被約準素構造と零pencilの全局所環を小さい補助問題として扱う。有効な成果・証明・再現資産は [課題別ノート](notes/research_notes.md) から参照する。

実際の証明書生成・通常照合、独立点検、組版、保存の確認範囲は [REPRODUCIBILITY.md](REPRODUCIBILITY.md) に記す。全既存証明の一括再監査・形式証明器・包括的な新規性確認・外部査読は完了していない。
