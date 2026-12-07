# 再現手順と検証範囲

2026-12-08 / v0.34

## 定数交叉と零基底の実標本

`verify_fivefold_constant_intersection.py` は全原点安定化群の一般行列と一次jet、二元形式の全線形・shear変換、L/V標準形の全評価恒等式、四小行列式、全定数直線の包含と八次元稠密性を検証する。`verify_fivefold_constant_determinantal.py` は小行列式・Hilbert–Burchのsyzygy・全Segre正規化写像・三積式・六導手恒等式・局所根被覆・三単根標本の座標軸idealを有理数上で再構成する。整性・全正規化・導手・一般三単根領域の完成環には本文の証明を併用し、別担当も証明を読解監査した。両検証器は証明書生成と通常照合がPASSした。局所正規化版は別担当も通常実行し、全正規化版は積表と自由加群表示を追加し、生成・通常照合ともPASSした。別担当も全正規化の証明とコードを独立監査し、通常検証を実行してPASSした。

`verify_fivefold_component_directions.py` はL/Vの原点微分が恒等の群作用で軌道方向を除き、全25正法座標と像補正を再構成する。全Jacobiと独立再生成した127式への全代入がQ(√7)上で零となることを確認する。L/Vはいずれもx19=1/4、x4=0に入り、重み付きスカラーε=4でx19=1にできる。これらは実在する全fiberの標本であり、チャート全体の分解や未知成分の捕捉を主張しない。

## x4軸の実点の全局所上界20

`verify_fivefold_x4_point.py` は全126 Euler方向から微分階数97・全接29・G/H軌道11/12・全H法17を再構成する。14二次式、真正な追加35初期三次式、Q上の七閉集合による被覆を全包含と三乗所属で検証する。標数32003で各制限の完全な標準基底を計算し、先頭単項式からも次元8/8/8/6/6/6/7を独立確認する。全分母が同素数と互いに素であることと、各次数の関係行列の階数不等式により、標数零の法次元≤8、全局所次元≤20を得る。全方向からの通常照合を親側でも独立実行し、本文の局所積分解・三次初期式・Q被覆・Hilbert関数比較を読解監査した。通常全再計算・証明書照合はPASSした。七つの全形式枝や正標数と標数零の次元一致を主張しない。

## 全syzygy加群と大域適合式

`verify_fivefold_global_syzygies.py` は全重み三模型を有理数から再構成する。既存753次非零小行列で有理数上のsyzygy基底を定義し、303本の一次係数と103本の選択二次係数の生成性に使う6082次小行列式を標数32003で再計算する。剰余は10370である。303四次式の独立性に使う1081次小行列式の剰余は25127である。全分母は32003と互いに素。Q上の上界6082と生成次数2/3のTor論証を併用し、有限体の非零性をQ上の下界へ用いる。証明書生成・通常照合はPASS、別担当がTor・局所化ideal等式・大域根基一致・四次独立性を読解監査した。最小追加本数103や有限体での消失の標数零への持上げは主張しない。証明書は選択小行列の添字を保持し、巨大な有理係数展開を保存しない。Python・python-flintを使用し、Singularや探索キャッシュは不要。

## 四・五様体の全内在的分類

現在の分類の入口は `notes/intrinsic_classification.md`。新しい検証器は全内在的bivector基底から式を再構成する。Euler延長自体のambient Jacobiを分類条件にしない。

```sh
python3 scripts/verify_intrinsic_reduction.py
python3 scripts/verify_intrinsic_fourfold.py --singular Singular
python3 scripts/verify_fourfold_rank_two_local.py
python3 scripts/verify_fourfold_open_orbits.py
python3 scripts/verify_fourfold_quartic_components.py
python3 scripts/verify_fourfold_quartic_ten_component.py
python3 scripts/verify_fourfold_quartic_classification.py
python3 scripts/verify_fourfold_cubic_classification.py --singular Singular
python3 scripts/verify_fourfold_gaussian_cubic_fibers.py --singular Singular
python3 scripts/verify_fourfold_cubic_boundary.py --singular Singular
python3 scripts/verify_fourfold_quartic_nonzero.py --singular Singular
python3 scripts/verify_fourfold_quadratic_classification.py --singular Singular
python3 scripts/verify_fourfold_nilpotent_corrections.py
python3 scripts/verify_fourfold_zero_covariant_corrections.py --singular Singular
python3 scripts/verify_fourfold_zero_branch_membership.py --singular Singular
python3 scripts/verify_fourfold_R1_membership.py
python3 scripts/verify_fourfold_cubic_nine_orbits.py
python3 scripts/verify_fourfold_cubic_nine_local.py --singular Singular
python3 scripts/verify_fourfold_affine_components.py
python3 scripts/verify_fourfold_affine_classification.py --singular Singular
python3 scripts/verify_fourfold_affine_membership.py
python3 scripts/verify_fourfold_affine_stabilizers.py
python3 scripts/verify_fourfold_affine_cube_membership.py
python3 scripts/verify_fourfold_residual.py
python3 scripts/verify_fourfold_rank_four_local.py
python3 scripts/verify_fourfold_rank_two_degree.py
python3 scripts/verify_fourfold_quadratic_rank_two.py --singular Singular
python3 scripts/verify_fourfold_rank_two_geometry.py
python3 scripts/verify_fourfold_affine_rank_two.py
python3 scripts/verify_fourfold_g7_corrections.py
python3 scripts/verify_fourfold_lt_corrections.py
python3 scripts/verify_fourfold_lie_components.py
python3 scripts/verify_intrinsic_fivefold.py
python3 scripts/verify_fivefold_radical_fixed.py --singular Singular
python3 scripts/verify_fivefold_full_local.py --singular Singular
python3 scripts/verify_fivefold_constant_strata.py
python3 scripts/verify_fivefold_first_obstructions.py --singular Singular
python3 scripts/verify_fivefold_quadratic_obstructions.py --singular Singular
python3 scripts/verify_fivefold_cubic_obstructions.py
python3 scripts/verify_fivefold_radical_direction.py --singular Singular
python3 scripts/verify_fivefold_rank_three.py
python3 scripts/verify_fivefold_linear_cover.py
python3 scripts/verify_fivefold_global_syzygies.py
python3 scripts/verify_fivefold_compatibility_bound.py
python3 scripts/verify_fivefold_positive_model.py
python3 scripts/verify_fivefold_constant_core.py
python3 scripts/verify_fivefold_constant_intersection.py
python3 scripts/verify_fivefold_constant_determinantal.py
python3 scripts/verify_fivefold_component_directions.py
python3 scripts/verify_fivefold_x4_point.py --singular Singular
python3 scripts/verify_fivefold_kernel_boundary.py --singular Singular
python3 scripts/verify_fivefold_kernel_stabilizers.py
python3 scripts/verify_fivefold_kernel_casimirs.py
python3 scripts/verify_fivefold_kernel_moduli.py
python3 scripts/verify_fivefold_casimir_field.py
python3 scripts/verify_fivefold_affine_nonintegrable.py
python3 scripts/verify_fivefold_cubic_thickness.py
python3 scripts/verify_fivefold_affine_thickness.py
python3 scripts/verify_fivefold_affine_moduli.py
python3 scripts/verify_fivefold_rho_strata.py
python3 scripts/verify_fivefold_rho_leaves.py
python3 scripts/verify_fivefold_negative_point.py
python3 scripts/verify_fivefold_negative_crossing.py
python3 scripts/verify_fivefold_rho_stabilizers.py
python3 scripts/verify_fivefold_rho_zero.py
python3 scripts/verify_fivefold_rho_zero_completion.py
python3 scripts/verify_fivefold_rho_zero_torus.py
python3 scripts/verify_fivefold_rho_one.py
python3 scripts/verify_fivefold_torus_geometry.py
python3 scripts/verify_fivefold_torus_moduli.py
python3 scripts/verify_fivefold_zero_decomposition.py
python3 scripts/verify_fivefold_zero_global.py
python3 scripts/verify_fivefold_one_branches.py
python3 scripts/verify_fivefold_one_positive.py --singular Singular
python3 scripts/verify_fivefold_one_moduli.py --check
python3 scripts/verify_fivefold_one_stabilizers.py
python3 scripts/verify_fivefold_one_m_leaves.py
python3 scripts/verify_fivefold_one_leaves.py
python3 scripts/verify_fourfold_cubic_nine_intersection.py --singular Singular
python3 scripts/verify_sixfold_intrinsic_step.py
python3 scripts/verify_sixfold_local_completion.py
python3 scripts/verify_sixfold_boundary_completion.py
python3 scripts/verify_sixfold_q30_completion.py
```

| 検証器 | 検証する主張と範囲 |
| --- | --- |
| `verify_intrinsic_reduction.py` | 四様体の正則Gaussian構造の全ambient Jacobi、接性、内在的六係数を検証。P4への射影の逆写像を両方向で確認し、括弧 `(rq−1)²/w` の一位の極が相殺しないことを検証 |
| `verify_intrinsic_fourfold.py` | 開Ga4軌道の全56 Euler基底、Jacobi324係数行・rank128、Ga4固定6とBorel冪単固定2、異なる対角重み、全接24/33、二次障害14/61、Gaussian標本の全接16を有理数上で検証。14二次障害のSingular基底から次元18を検証。全T固定5 A2のideal一致、W(A1)の四軌道、五標本の全接8・軌道6・族込み8とrank4を検証 |
| `verify_fourfold_rank_two_local.py` | z55汎関数の双対巡回rank48と例外8空間、全成分open捕捉、全54方向の正重み、23像の有限多項式消去、全31変数105式・次数≤9、Gaussian14パラメータの全Jacobiと17式の素グラフを再生成。全最小素分解は未実行 |
| `verify_fourfold_open_orbits.py` | 追加二つの多項式Poisson族の全恒等式、全56 Jacobi方向で接8、全G軌道7とスカラー込み8、安定化Lie Ch、Weyl/中心作用。線形A4・四次元二次錐のGa4飽和模型、全唯一二次関係と有理逆写像のrank4も検証。一般同型λ~−λの幾何証明を併用 |
| `verify_fourfold_quartic_components.py` | 三quartic標本の全Jacobi、全接8/8/9・G軌道7/7/8・H軌道8/8/9、次数と定数部による分離、SL2不変射影、Weyl作用、μ6固定全10変数idealと五素idealの交わりの完全一致を検証。一般同型λ~−λと有限安定化群μ6は本文の幾何証明を併用 |
| `verify_fourfold_quartic_ten_component.py` | L6の全相互括弧とPfaffian、q2の全56方向の接12・実族10・全二法二次正則列、全Q[s]の二法核と二次像恒等式を検証。一般Hilbert関数(1,2,1)・重複度4、一般同型(s,λ²)、安定化自明・有理性には本文の全形式環と群作用の証明を併用。q0の真正三次初期式も検証するが、全quartic尽性・q0の唯一成分性は主張しない |
| `verify_fourfold_quartic_classification.py` | 全56 Euler基底から、最高係数と四平行移動を除く全21変数98式を再構成。最上位14式と二つのtransvectantの線形包一致、SL2表現作用、純六次冪固定fiberの全ideal=(c0,c1,c2,w²)、Sym6残余零の半単純一点・冪零三点の全fiber、新Q7の全接7・G軌道7を検証。全四次開のスキーム同型と全層の帰属は本文の同変性・閉包の論証を併用。全素分解は未実施 |
| `verify_fourfold_cubic_classification.py` | 純三次12方向の全8二次式、G6/B5/B4の幾何的素、実多項式写像からの消去、根基の両包含を検証。59非零剰余の各三乗所属と47平方非零はnilradical全体の三乗零とは区別する。新E9の全接9・実族9・非零Pfaffian、五根の全60三点像、全群作用・μ3・一般同型を確認。B4全fiber A4、B5幾何的一般全fiber A4×双数の線形階数・全パラメータ核・二次障害も検証 |
| `verify_fourfold_gaussian_cubic_fibers.py` | Gaussian三次錐の全チャートの小行列式・単位ideal、五例外の全43低次消去と全128式再代入、Θ0の四被約枝、P1の全一法二重環、P3全族のC10への明示退化を検証。全Gaussian最高項の被覆と全成分性は本文の群作用・形式消去を併用 |
| `verify_fourfold_cubic_boundary.py` | 非Gaussian三次の全最高項被覆、B5の全一変数例外（r=1/4と二次無理比率を含む）・固定fiberのideal、B4全境界、各枝の全帰属、三つの新全成分の全接/G/Hと安定化を検証。全43低次方向を保持 |
| `verify_fourfold_R1_membership.py` | R1全族・P2族・全五パラメータ変形の元128式、実群作用での復元、全56=実族9+像44+法3、四次までの厳密所属からNakayamaによる全局所次元9と指定法切片の長さ10を検証。この検証器単独では一般重複度10や指定点の唯一性を主張しない |
| `verify_fourfold_cubic_nine_orbits.py` | 全56基底・128式からP2族のJacobi、全rのG7/H8/族9、残余トーラスとshear、(r,λ)の不変性・有理正規化を再生成。全有限安定化も尽くす群作用の証明と合わせ、sJ≠0全体の幾何商A1×Gmと全安定化Gaを得る。r=0の局所環一定性は主張しない |
| `verify_fourfold_cubic_nine_local.py` | Q(r)上で全56=実H8+dr1+像44+法3、全128式、相対2/3/4jetの長さ7/10/10、全15四次単項式の所属とcompact三法idealの双方向一致を再生成。相対Nakayamaと実群作用により一般全局所環・重複度10を得る。全pivot/分母の非零開を保持し、群と商パラメータを凍結しない。Singularで第四jet・compact環の長さも照合 |
| `verify_fourfold_affine_membership.py` | 三単根六族、二重根十二族、零modular全族の帰属、全パラメータpencil、H7/H9の正確純二次退化、一次の新七成分二つの全局所環を検証。A7,mod2は全二法m²、A7,vertは全四正法・長さ11・Hilbert(1,4,5,1)。cube四族は次の独立検証器 |
| `verify_fourfold_affine_stabilizers.py` | 忠実Leviの有限中心、全アフィン同型idealの両包含、全群法と逆元、全安定化Ga²/Ga×μ3、全非零スカラー同型、固定最高一次部の全定数fiber、二つのPfaffian恒等式を検証。Lie安定化だけから有限群を推測しない |
| `verify_fourfold_affine_cube_membership.py` | 三重根の四アフィン成分をZ0/E9/C3_8,a∩C3_8,b/C3_9へ含める全係数多項式曲線を検証。全128式Q[t]/Q[r,t]恒等式、群作用による復元、全56接とG/H/実族の稠密次元、最高三次Pf非零・非三乗性を確認。有限jetによる存在推測ではない |
| `verify_fourfold_quartic_nonzero.py` | 全56から21変数98式を再生成し、全evenの三変数ideal一致と五族Jacobi、単純根補題の全六消失次数、単純根切片のJ⊂R・R³⊂J・R²⊄J、全多重根二型の14×10行列と全例外値、残る六全fiberを検証。全H軌道の被覆・閉族の幾何と併せ、四次開の被約成分が正確八つであることを証明。巨大な全素分解・全境界の厚みは主張しない。保存JSONを入力にせず全式を再生成 |
| `verify_fourfold_quadratic_classification.py` | 純二次全21方向の40式を共変量の半単純・冪零・零の三切片へ分け、幾何的素の交わりとのideal一致または根基五乗の包含をSingularで検証。全16一次・6定数方向の全パラメータ小行列式と全例外値、半単純最高項のfiber A4/A5とGaussian A8を認証。四共鳴点の全56接8・G軌道7・H軌道8・Pfaffianを検証し、既知一つと新三成分を分離。冪零・零の補正は次の二検証器が扱う |
| `verify_fourfold_nilpotent_corrections.py` | 三正規化直線の全パラメータminorと全例外値、全16一次・6定数補正、唯一の交差fiberとその二枝の明示退化、四新成分の全Jacobi・接7・実族7・Pfaffian・分離不変量を検証。一般同型と安定化単位成分は群作用の証明を併用 |
| `verify_fourfold_zero_covariant_corrections.py` | 零共変量全最高項の被覆、非Gaussian三代表の全fiber A4、Gaussian通常A5、半単純例外とC10への退化、冪零四型の全fiber idealを再構成。Θ7の全9変数11式、五絶対素との根基一致、冪零指数4をSingularで検証。三rank4枝を全成分数へ加算しない |
| `verify_fourfold_zero_branch_membership.py` | R2/R3の全56接10、全G軌道7/8、固定重み、全46像方向の形式的消去と正重み有限グラフ、元の全128式への逆代入を検証。全法idealの一致からR2通常三重点・平方零長さ2、R3唯一全成分Z8・法長さ5を得る。R2三実曲線の既知成分帰属、Z8のμ3安定化を幾何証明と併用。R1一点の実三次曲線の全Jacobi、最高項のΘ0共役、Pfaffian、接・軌道も確認するがR1全帰属は別のR1検証器が扱う |
| `verify_fourfold_affine_components.py` | 二つの次数一代表の全56 Jacobi接9・G軌道7・全二法障害m²、Pfaffian、反転固定、全modular四模型の18/13/12/12変数・14/9/8/9式を検証。全完成環・一般重複度3は実G作用の形式的積分解とNakayamaを併用。一般安定化Ga×μ2はmodularベクトルとPfaffian支持から証明 |
| `verify_fourfold_affine_classification.py` | modular四全模型から、三単根15被約点とS3の七軌道、二重根九基底曲線と四つの異なる定数核跳躍、三重根五成分と全例外値、零modularの共通因子行列式模型を検証。根基・定数線形系の両包含と全小行列式をSingularで確認。群軌道・素性・非包含の幾何と合わせ、次数≤1のrank4被約台が正確23成分（8×2,7×21）と証明。全56空間の成分への帰属はaffine_membershipとaffine_cube_membershipで別途検証 |
| `verify_fourfold_rank_four_local.py` | 元の31変数・105全式を再生成し、定数4と正重み方向の分解、行列式1の二次座標変更、cだけを単元とする六pivot、全行操作行列と三次二方向の多項式左逆を検証。一次一・二次六・三次二の全消去から全22変数模型を得る。元の105式を全て保持するが、22変数idealの巨大展開・最小素分解は未実施 |
| `verify_fourfold_residual.py` | 共通並進因子のL10、全接14・軌道7・実族込み11、全三法の五二次式と全三次生成、優越四族上の全kernel・二次障害恒等式を検証。一般重複度5を本文と併せ認証。全31偏差模型105式・次数≤8と全rank≤2の23変数164式・次数≤9を再生成し係数ハッシュを比較 |
| `verify_fourfold_rank_two_degree.py` | 全213 Jacobi+Pfaffian二次式からquartic開の40像・15自由の有限消去とGaussian全minor一致、純cubic18 Segre minors、二SL2型×四層の全40法微分の同時三角化、純二次G3の二代表の全微分rank40を検証。次数収縮の幾何証明と合わせ、非Gaussian rank≤2の次数≤2を証明 |
| `verify_fourfold_quadratic_rank_two.py` | 純二次全21方向の62式と四つの幾何的素を直接構成。J⊂R、R²⊂J、全Hilbert差27t²+71t³+t⁴、非包含性、明示非零nilpotentをSingularで検証。幾何的絶対素性と合わせ、根基・平方零nilradical・primary分解を決定 |
| `verify_fourfold_rank_two_geometry.py` | 定数因子三型の全Jacobi fiberの根基、D7の二成分への退化、C11の一般四不変量の正規化式と全六Lie方向の24恒等式を検証。全定数因子locusと全一般同型には本文の群作用の証明を併用 |
| `verify_fourfold_affine_rank_two.py` | 全次数≤1の22方向を三法線型の全支持空間へ還元し、各全Jacobi五式・全場合分け・Gaussian共通二因子・全パラメータ定数因子を検証。線形空間補題と合わせ被約尽性を得る |
| `verify_fourfold_g7_corrections.py` | 全G7最高項の全チャートを射影行列式で覆い、次数0/1の全22方向の階数を一様認証。例外の全213式idealを(sK,sJ,sH)へ同定し、Gaussian A5とC11内A7を確認。正重み収縮の証明と合わせ固定fiber全schemeを決定 |
| `verify_fourfold_lt_corrections.py` | L3/T3の全16一次・6定数方向、小行列式の全パラメータ恒等式と全十候補値を検証。正確二例外ρ=−3/5,1と全固定fiber A4/A5を多項式正規化の証明と合わせ決定 |
| `verify_fourfold_lie_components.py` | q2と(e−∂d)∧(h+z)の全56Jacobi接7、全G軌道6/7、ρ込み7を検証。全族安定化・ρ=−3/5への退化・分離の閉安定三空間・P4のJordan(4,1)/(5)と全3-minorsのgcdを認証 |
| `verify_fivefold_constant_strata.py` | 全126基底の別開座標、半単純水平定数の群作用、全パラメータの微分行列の単位操作と跳躍ideal(α−1,β−1)、全450括弧像上の次の微分と127次元障害商を検証。Bianchiの全重み帰納法で生成本数上限127を得る。高次生成式全展開・最小素分解は未実施 |
| `verify_fivefold_first_obstructions.py` | 全126基底から22正重み法方向と最初の三二次障害を再生成。Hessian階数18/10/10、共通radical次元1、三つの7×7小行列式のP2上の共通零点不在を三chartのunit idealで検証。incidence次元とCI・Serreの証明を併用し、正規整完全交叉dim19・次数8を得る。全Poisson局所ideal・全通常接錐の既約性は主張しない |
| `verify_fivefold_quadratic_obstructions.py` | 全126方向・全28法・全406偏極対から通常二次57式=3xx+48xy+6yyを再構成。零重み交叉81対の消滅、平方零nilradicalの余核表示、双対行列の二射影chartの加群等式から全M階数3/2/0と支持K≅A3を検証。二次障害環と全接錐を区別 |
| `verify_fivefold_cubic_obstructions.py` | 全126方向から重み三の108係数、raw rank59、二次倍66、新49=48xy+純三次1を再構成しideal生成の両包含を検証。K制限ideal、rank3開の45適合minor、e12の第二jetと第三jet不整合、六次拡大minor値−58/3を確認。零重み復元の全接錐排除と局所上界31は本文の重み証明を併用 |
| `verify_fivefold_radical_direction.py` | K上の全六法閉制限を全重み8まで計算し、h(h+rs)の二A3枝と原点支持の平方零nilradical長さ2を決定。実三族の全126接17/16・G15/H16・族込み17/16から新17/16全成分を認証。既存T固定成分の全点G≤12による分離は本文を併用。rho曲線の全Jacobi、全四法制限と自由因子不存在も検証 |
| `verify_fivefold_rank_three.py` | 全重み三式をQ上で再構成。固定22×6線形切断、全Jacobian小行列式と45六次適合式について、次数10の選択3003次小行列式をmod32003で再計算。分母と非零値を確認し、本文の射影次元・Serre・全接錐の論証により必要CI18の正規整性と全局所次元≤29を得る |
| `verify_fivefold_linear_cover.py` | 次数二759×1056行列の階数753を有理数上の上界と非零小行列式で証明し、十九個のBℓM=ℓ²IをQ上の全係数で照合。全チャートとnilmodule有限核の長さ17は本文の加群論を併用 |
| `verify_fivefold_compatibility_bound.py` | 全重み三を再構成し、22×11切断の単射性、198次小行列式6599と次数五の3003次小行列式28518（mod32003）を再計算。有理定義の330一次syzygy、全非零切断点rank3、射影次元論と全接錐への持上げにより全局所上界24 |
| `verify_fivefold_positive_model.py` | 零基底の全25正法方向と像88方向、全127生成式（重み別3/49/64/11）、全次微分の階数、五つの標本の直接Jacobiを再構成。全ideal生成性は本文のBianchi帰納。`--export build/q000-positive.sing`で全idealを任意出力。全相対零重み依存や最小生成本数は主張しない |
| `verify_fivefold_constant_core.py` | 十七成分のEuler標本・評価写像の十次非零小行列式、Ga成分の全三パラメータ評価、L/Vの全係数変換とγ退化を確認。全A10/定数直線の含有と十九通過成分は本文の優越性・閉性・既存成分認証を併用 |
| `verify_fivefold_kernel_boundary.py` | q*の全126固有方向、像107・軌道15・法4、全重み8までの有限像消去、全ideal=(XY,XZ,XT,YZ,ZT)をSymPy/Singularで確認。三枝の実標本の全接17/16/16、G/H15/16、Euler縮約階数22/32/28と対合を再計算。本文と併せ第六成分・正確三通過成分・滑らかな交叉を得る |
| `verify_fivefold_kernel_stabilizers.py` | 全126方向からP17を再生成し、Q[r,s,c,c^-1]上のLie恒等式、実大域行列の交代形式保存、有理ODE・初期値・Jと正規化公式を確認。三標本では全チャート多項式の引戻しを照合。同型の十分条件と一パラメータH表示を検証し、必要性と全有限群は次の検証器・本文で扱う |
| `verify_fivefold_kernel_casimirs.py` | 二既存証明書の完全Euler係数から全パラメータJacobiとPfaffianを再計算。三次切断125次元・微分写像rank124、全係数のG、alpha=F dG−3G dF、pi(alpha)=0を確認。三新成分の一般元の大域有理Casimirを本文のH飽和と組み合わせる |
| `verify_fivefold_kernel_moduli.py` | 全126方向からの再構成、全テンソル変換、任意GL2・根基倍率の共変性、二元三次式と判別式、実際のS3生成行列・倍率±1・群関係を有理数上で確認。全同型の必要性・尽性は本文の順序付き二平面の内在的復元と併用し、crs≠0でH分類J、G分類(J,c⁴)、全群μ3/S3を得る |
| `verify_fivefold_casimir_field.py` | 既存Casimir証明書を再生成して完全照合。三族のGの縦次数2、全パラメータの指定基底点での二次式、Q[t]上の非零行列式を確認。本文の幾何学的整性・相対代数閉性から全中心C(f)、一般Uファイバー一葉を得る |
| `verify_fivefold_affine_nonintegrable.py` | 全126方向から五族を再構成、全Jacobi、Ga1固定、Q(p,q,s,t,γ)上のH＋族rank17、全六法方向の三次初期26式とGB・冪所属・Artin長15、Q(p,q)上の全Jacobi微分rank105を確認。本文と併せ新17全成分・一般重複度5≤m≤15を認証。全座標変換も検証し中心C・指数関数の稠密葉の証明を支える |
| `verify_fivefold_cubic_thickness.py` | rhoの全126重み方向と16法表現、実qλ族、全接16・軌道14・族込み15、全パラメータの二次補正とt³可除性・非零三次障害を有理数上で確認。本文の相対陰関数定理と両包含から全完成環C[[14,z,t]]/(t³)、新15全成分・一般重複度3を得る |
| `verify_fivefold_affine_thickness.py` | Q(p,q)上の全105像と4法を再構成。定数Artin環Aの全乗法・Hilbert(1,4,7,3)・長15・socle4、A係数の全Jacobi、全Euler係数の基点正則性と126微分同型を確認。本文の全射と全次数Hilbert上下界から全完成環C[[17]]⊗A、唯一成分・CM型4・一般重複度15を得る |
| `verify_fivefold_affine_moduli.py` | 基底零因子、実大域行列、全十括弧の全パラメータ変換、正規形、H不変量(D,Z)とG不変量(D,A,B)、Gaと特殊反転有限商、t=0の多項式Casimir座標を確認。全同型の必要性は本文の全自己同型還元と併用 |
| `verify_fivefold_rho_strata.py` | Q[lambda]の全重みSmith形から正確8接層。正常化群の全係数と反転、全lambda同型、二共鳴点の109像方程式の厳密消失と残余両包含、primary交叉、新15成分の全接・軌道と負共鳴のH Lie特性多項式を確認。全成分下界11を認証 |
| `verify_fivefold_rho_leaves.py` | qlambda全族と二共鳴代表の多項式積表示・逆写像・全括弧、負共鳴代表の全PfaffianとCasimir・有理逆写像を確認。二次/三次切断表示と本文の有理座標体から四成分の全中心C(h)、指定開の全葉、一般閉包の有理性を得る |
| `verify_fivefold_negative_point.py` | 全126方向の109像・15軌道・2法、全二次像商rank3と非零minor、Poisson直線と各軌道を確認。Nakayamaを併用して全環C[[15,x,y]]/(x,y)²、一般重複度3・CM型2・第十二成分を認証。全多項式座標・中心・標準chart葉・一般有理閉包も確認 |
| `verify_fivefold_negative_crossing.py` | 二トーラス全126重み、108像・14軌道・4法、zv/zwの全二次像商、正重み≤12の全消去・61項Eulerグラフと全95残余係数、ideal=(t³,t²w,v²w,tv)、primary交叉とHilbert/CM型3を検証。零重みの単元持上げを併用し全I=(zv,zw,tv,v²w,t²w,t³)、正確三枝・交叉長1/2/2を得る |
| `verify_fivefold_rho_stabilizers.py` | 四点の全Lie核と全中央化群の126Euler係数を検証。重複固有値とp0の根基shearも保持し、有限部分を含む全G/H群μ3/Gm、μ4/(Gm×μ2)、1/Gm、1/Gmを得る。全非零スカラー同型とp3法方向のμ3作用も確認 |
| `verify_fivefold_rho_zero.py` | 全126方向のT作用、13軌道・7法・106像、非零重み像90方向の消去、固定23変数の全246係数と72式の線形包一致、全二次/三次像消去・八二次と真正三次初期式、根基五線形空間を確認。有限型étale模型と中間評価15〜16・一般安定化Gm包含を本文と併せ証明。下記五次検証で局所次元15を確定し、全被約枝の尽性はzero_exhaustionの本文・検証器で扱う |
| `verify_fivefold_rho_zero_completion.py` | 全106像を五次まで消去し、多項式倍を含む切断Macaulay閉包を再構成。元の残余係数の明示多項式線形結合でx2²x5³をm6を法として証明。必要初期ideal17本GB・法次元2、実二パラメータ族＋G軌道の階数15を確認し、全局所次元15を得る。全被約枝はzero_exhaustionで尽くし、全primary構造は未決 |
| `verify_fivefold_rho_zero_torus.py` | 実eta曲線の全Jacobi、Sp4共役、全126方向とT²固定9方向、105非零重み像消去、全7変数10式から四軸idealへの両包含、全normalizerと原始指標・アンカー正規化、四軸の大域三クラス、一般全群・節点自己交叉を検証。一般15接と実15族により新三全成分を認証 |
| `verify_fivefold_torus_geometry.py` | 三実直線の全Euler/Jacobi、全非零tの双方向有理逆変換と全十括弧、rank4の全Pfaffian、整数核と中心・葉の算術層を支える係数行列階数を確認。全中心・葉の完全性とvery generalへの移行は本文の格子証明、rho積型との双有理非同型はGoodearl--Launoisの一次資料を併用 |
| `verify_fivefold_torus_moduli.py` | 全126Jacobi列・全15G方向のQ[t] Smith形から四軸全tの軌道13/14と全接跳躍を確定。外積Weyl作用・全32 transporter idealの両包含を検証。全同型・有理商・節点正規化の連結二重被覆と符号線束は本文を併用 |
| `verify_fivefold_rho_one.py` | 全16法二次障害41式・225GB、唯一最大標準五座標空間と最高次元素点の一次生成証人を再構成。既知K17所属と併せ局所次元17・HS重複度1・唯一17通過成分を証明。零基底15変数18式と正像80の六ブロックを再構成し、全有限再帰を支える。全零依存を持つ相対残余idealは未展開・未分解。正13法zero fiberの全展開は下記の新検証器で扱う |
| `verify_fivefold_zero_decomposition.py` | 全23変数72式を再構成し、dと原点単元だけを用いて16像を消去。全32残余の正確三枝分解・原点正則Euler族・全Jacobi・全接15・共通線全接19を確認。d=0側の二因子関係も七つの単元消去と明示所属恒等式で検証。飽和・pinch正規化とconductorは本文を併用 |
| `verify_fivefold_zero_global.py` | Sp4最大トーラスへ共役した三直線・全126接・全15Lie方向・一般rank4を検証。W(C2)全8元×9比較の72 transporter idealを厳密に解き、二大域クラス・有理商・全一般安定化群を認証。全成分性と旧15成分との分離は本文を併用 |
| `verify_fivefold_zero_residual.py` | 全23変数72式をEuler模型から再構成し、d=b=0の全式をa≠0・a=0へ分け、三つの被約閉包と除外境界の包含を確認。全多項式Euler族、七法素ideal、pinch正規化と全一般重複度1を検証 |
| `verify_fivefold_zero_b_open.py` | d=0,b≠0の全像9方向と法2方向を単元消去し、全idealを(gQ,eH)へ簡約。rho三重枝と三被約枝の分解、全Euler族、全126接・15Lieと族微分を検証 |
| `verify_fivefold_zero_exhaustion.py` | 残余六族のH1PS同変性と、二Sp型・四T型代表族への全係数移送を確認。既存d開三枝と合わせた十形式枝・六大域成分、全HS重複度15への論証は本文を併用 |
| `verify_fivefold_sp_geometry.py` | 三直線全非零パラメータのlog-canonical五トーラス、全10括弧・双方向逆写像・Pfaffian・整数核を検証。零パラメータの中心と非退化行列も別計算。全中心・葉は本文と既知のlog-canonical理論を併用 |
| `verify_fivefold_one_branches.py` | 非零冪零曲線の全Jacobi・全接16/GH14/14・全二法と三次障害、真のSL2零部分表現を再構成。正13法の全像補正262単項式と全715残余を125独立式に圧縮、次数≤9・重み≤10を検証。`--export-singular`で全有限idealを出力。全(t³)と全被約枝帰着は同変性・重み・本文証明を併用 |
| `verify_fivefold_one_positive.py` | 上記全125式を再構成し、重み3/4の根基、零Sym³上の二閉制限の全ideal等式、非零Sym³チャートの三所属証人と二グラフを有理数上で確認。全六枝への全式代入、全126接・15Lie・外積縮約とPoisson rank4の標本、M全族の安定化恒等式、L/Vの全Lie核を照合。SL2による全チャート捕捉・六正枝から七形式枝・七大域成分・新三成分の分離は本文の証明を併用。Singular 4.4.1を使用 |
| `verify_fivefold_one_moduli.py --check` | M全模型・125式、shearとSL2同変性、全zでG/H/族14/15/16のSmith、全正規化群の列と比率の排除、四全係数ideal・z±1の全群関係を検証。全同型の必要性と一般商の降下は本文。通常照合は--check、無指定は証明書生成 |
| `verify_fivefold_one_stabilizers.py` | L/V標本の全Euler共役、全正規化群の両成分、根基shearを含む必要十分条件、中央μ2商と全群の積法則・スカラー指標像を厳密検証 |
| `verify_fivefold_one_m_leaves.py` | M全正規形のEuler復元、全Jacobi・五Pfaffian・中心微分・双方向有理逆写像・全六相対括弧・非退化PfaffianをQ(s,k)上で検証。対数部分体の全括弧と二次拡大式、s=0のDarboux対も検証。全中心・全fiber・拡大次数は本文を併用 |
| `verify_fivefold_one_leaves.py` | L/Vの全126 Euler共役とJacobi、対数積型／有理fiber型の全括弧、双方向逆写像、相対行列式、VのDarboux対をQ(√2)上で確認。全中心・全fiberとLのDarboux不存在は本文を併用 |
| `verify_fourfold_cubic_nine_intersection.py` | p0で全56方向の接14・G7/H8、全六法と42像の直和、C10実二族とC3_9実族、全r Pfaffian恒等式を検証。七次までの全像消去と局所標準基底からHilbert(1,6,17,32,45,63,71,75)、初期根基(x3,x4,x5,x1*x2)を認証し全局所次元10。全完成環・スキーム交叉の厚みは未決 |
| `verify_sixfold_q30_completion.py` | 全222像・8法の五次2853残差、全単項式倍530次元、次数別2/24/116/388、六つの真正な五次単項式と法Hilbert関数(1,8,34,96,214,404)をQ上で再生成。根基は不変、全局所次元26/27は未決 |
| `verify_fivefold_full_local.py` | 全126基底の次数分解10/35/45/31/5、指定定数点の全接38・軌道10、全像88のブロック行列と全28法、有限再帰の有理標本評価を検証。Ga4標本の37二次障害と三層の飽和・Hilbert計算から全局所次元≤24。全362式の単項式展開・最小素分解は未実行 |
| `verify_sixfold_boundary_completion.py` | r1/r2の全7法三次jet、線形形ℓとa5²、正直線の全224像の定行列式・全252接同型を検証。重み、Nakayama、形式Morseによる全次数の証明と合わせ、全完成環C[[25,u,d,z]]/(uz,zd²)、二primary成分・交叉・nilradical・Hilbert級数を得る |
| `verify_intrinsic_fivefold.py` | 全126 Euler基底、全8001偏極括弧のrank450、Borelの8生成元の共通核2、全接79/68。全T固定ideal7式と8直線のscheme一致をHilbert級数と評価階数で検証。Weyl二軌道、二標本の全接16・軌道12・族込み16、Gaussian全接21、Ga4固定25方向と35二次式を検証 |
| `verify_fivefold_radical_fixed.py` | Ga4固定全25方向、Sp4同変三次式座標、35/45式・Hessian表示、J0²⊂I、Veronese annihilator、144加群関係、正確Hilbert級数、scroll sliceの全ideal一致、全接35/48と非Gaussian rank2標本を再生成。素性・正規性・全次数module同定は本文の幾何証明を併用 |

依存はPython 3.12、SymPy 1.14.0、python-flint 0.9.0。四様体の局所上界および五様体固定schemeのGröbner計算にはSingularも使い、`--singular /path/to/Singular` を指定できる。JSONは証明書として保持するが、巨大な展開済みideal・Gröbner基底・中間ログは再生成可能なので収録しない。通常モードも全係数を再計算し、記録した結論を読むだけではない。証明書再生成は各検証器のCLIに従う。三次・零共変量の全局所環・アフィン全分類の証明書再生成は `--write` を使う。四次非零残余の検証器は毎回全式を再生成し、別途JSONを保存しない。五様体定数層は `--write`、六様体q30は `--write-certificate` を使う。

既存の内在的方程式、有限模型、11次元成分の厚み、quartic三成分、五様体固定scheme、六様体の全二重環・境界環には、それぞれ生成時と通常照合のPASS記録がある。今回の四様体次数上界・定数因子幾何・五様体定数層は、生成と通常の全再計算・照合がPASSした。四様体の次数上界では別担当による証明・全コードの読解と通常照合も行った。純二次全schemeも生成と通常照合の双方がPASSした。六様体全五次jetも定義入力からの全再計算と通常照合がPASSした（約5分）。既存全検証器を今回一括再実行したという意味ではない。

Borel固定点定理から全成分捕捉へ進む論理、族次元と全接次元による成分性、T安定化群の単位成分と正規化群による成分の相違、Hilbert級数一致によるideal一致を独立に点検した。二次障害からの局所上界は全高次局所idealの分解ではない。五様体では全次数のSchur/Borel–Weil全射、RRの次数上界に基づく七値比較、B上の144関係の全次数生成を独立監査した。六様体では全双数族の接同型によるI⊂(d²)と非零二次障害による逆包含を独立に点検した。新しい11次元成分の全成分性・一般重複度5、quartic三成分の分離・一般同型・安定化群、五様体の全次数有限再帰と定数捕捉、六様体の重み付き全像消去・Nakayama・形式Morseを独立に論理点検した。これらの全完成環の主張は有限jetだけからの推測ではなく、本文の全次数の論証を併用する。四様体の次数収縮とHankel座標でのP4正則延長、純二次四素の幾何と原点primary分解、定数因子の全fiberと一般同型、五様体の安定化群根基の復元とBianchi全次数縮約も独立に論理点検した。形式証明器による検証・外部査読は未実施。

六様体の四次計算は `verify_sixfold_intrinsic_step.py` に保持する。現在の最上位の再現先は `verify_sixfold_q30_completion.py` であり、全五次初期ideal K5=K4+x7²(x3,x4)³+x4²x6x7(x3,x4) を決定する。法Hilbert関数は(1,8,34,96,214,404)、軌道22方向を加えた全環では(1,30,463,4892,39770,265196)。実装は全法二次括弧と全Jacobi線形化で既存辞書表示との一致を確認し、FLINTで有理数の全計算を行う。標数65521の六次Hilbert値678は有限体の観察にとどまり、標数0の証明書には含めない。全完成環・局所次元26/27は未決。

## 現行成果の検証と論理点検

Q000の十九線形チャート、全適合条件の次元上界、全正重みfiber、十九成分の共通定数退化の四検証器は、証明書再生成と通常の全再計算・照合がPASSした。十九個のBℓM=ℓ²IはQ上の全57加群恒等式を確認し、nilmodule有限核の長さ17は次数二の一致と低次数生成性から証明した。適合条件の330一次syzygyはQ上の逆行列で厳密に定義し、分母が32003で可逆なことを確認してから二つの非零小行列式6599・28518を使う。有限体の消失から標数零の階数上界を推測しない。別担当による通常再照合と、全非零切断点でのrank3、射影次元論、全拡大小行列式を経由した全通常接錐への持上げの監査も完了した。全局所上界は24、既知十七次元成分の含有により下界は17である。

全正fiberの127式は、全Euler括弧・像消去・次微分の階数を再構成し、重み6/7の単射と8の標的零を確認した。別担当は通常照合に加え、保持座標の選択とBianchi帰納によるidealの両包含を点検した。十九線形チャート上の次数2/3/5/8/9への消去も独立に確認した。これは零重み三変数を固定した全fiberであり、全相対環の分解ではない。共通定数退化では十五固定標本と二つの実Cartan族方向の評価優越性、L/Vの全γ直線への退化、Gaussianのrank2制約、定数三パラメータのH同型による不可消去性を点検した。未知成分の捕捉、全二十成分の尽性、全相対primary構造、包括的新規性、形式証明器・外部査読は未確認。既存全検証器を今回一括再実行したものではない。

Mの同型、L/Vの全群、Mの中心・葉、L/Vの中心・葉の四検証器は、証明書生成と通常の全再計算・照合がPASSした。Mでは全125残余からの族復元、多項式shearとSL2生成元の全Euler恒等式、全15LieのQ[z] Smith、正規化群の全成分・列直線・列比率の排除、四つの全係数ideal、z=0/±1と中央符号商を含む全群を検証する。別担当も旧rho用の独立作用実装で四idealと正規形を照合し、二つの例外H群の異なる中心、商関数体の降下を点検した。L/Vでは全正規化群の根基shearと全有限成分を保持し、全126係数で必要十分条件を確認した。三つの葉計算は全Jacobi・全有理括弧・双方向逆写像・非退化行列を確認し、全中心の尽性と全表示fiberの非空性・連結性は原稿の証明を独立点検した。Mの対数部分体の指数は正確二であり、全体の対数表示とはしない。LのDarboux不存在は再確認したGoodearl–Launoisの一次結果と本文の定数項証明、VとMのs=0のDarboux対は直接計算による。四検証器にSingularは不要。形式証明器、外部査読、包括的新規性確認、既存全検証器の今回の一括実行は行っていない。

k=1の正十三法fiberは全125式から正確六被約成分へ分解した。新検証器は証明書生成と通常の全再計算・照合がPASSし、別担当も全チャートの分解、Veronese錐を含む全制限idealの交叉、SL2同変形式模型の正重みによる代数化、完成後の整性を点検した。全零基底の既存帰着と合わせた七形式枝・七大域成分の尽性、新16・15・15成分の全接次元と族次元の一致、既存成分との分離も独立に確認した。全Euler標本から全126方向・全15Lie・外積縮約を別計算し、M/L/Vで接16/15/15、G14、H15、縮約階数36/30/26が一致した。M全族の多項式安定化、Lの半単純核、Vの平方零核から一般安定化単位成分Gm/Gm/Gaを得る。全零基底依存のprimary構造は未決であり、特殊fiberの冪零部分を成分の一般厚みへ読み替えない。一般構造の有限成分群は上記の四検証器と本文で決定した。旧 `verify_fivefold_one_branches.py` の変更は再利用する模型を返す選択肢の追加で、既定の証明書出力を保ち、旧検証器自身の通常再照合もPASSした。形式証明器による検証ではない。

零共鳴点の全被約十枝・六大域通過成分を、d開三枝、d=b=0三枝、d=0,b開四枝の全式による被覆で決定した。b閉側はEuler模型からの標準再構成と証明書照合がPASS、b開側も証明書生成・通常再照合がPASSし、独立担当が十一段消去と五残余の短形を再実行して一致を確認した。全六Euler族のH1PS同変性、既存Sp二族・T四軸への全係数移送、全126接・15Lieの標本を確認した。形式局所化の議論では、逆元を持つ像消去を形式べき級数への無条件代入とせず、全有限模型の恒等式・素点の分数体・原点正則グラフを用いる。三pinch枝と一般長さ3のrho枝から全HS重複度15を得るが、全primary構造や埋込素の計算とは区別する。Sp型三表示直線の全log-canonical座標と零パラメータの中心・葉の新検証器は生成・通常照合ともPASSした。形式証明器・外部査読・包括的新規性確認は未実施。旧全検証器の一括再実行ではない。

負共鳴の二法点・全三成分交叉・四稠密軌道の全安定化群・k=0の全有限模型に関する四検証器は、証明書生成と通常照合を実行した。別担当による通常再計算と原稿の論理点検も行った。Nakayamaによる全平方零環、二トーラスと単元を用いた零重みの全復元、全中央化群（根基shearを含む）からの有限群排除、非零重み像の一つの単元による消去とétale開像を確認した。k=0の初期五空間は全局所枝とは数えない。全次元は追加の五次計算で15と決定し、現在は全被約十枝まで分解した。全primary構造は未決である。これら四検証器にはSingularは不要。既存全検証器の一括再実行、形式証明器、外部査読、包括的先行性確認は未実施。


五様体の全通常二次・重み三・K上の全閉制限、四様体のC3_9/C10交点に関する四検証器は、全方向からの証明書生成と通常の全再計算・照合がPASSした。作成担当とは別の担当も通常実行した。全二次の加群chart、重み三ideal等式、実六次minorによる分岐弧の排除、四様体の有限七次初期idealから局所上界10への論理を独立点検した。K上の全六変数再帰と二実三族も別途再構成し、全重みidealと標本二組の全接/G/H/族微分が一致した。既存T固定二成分の全点G≤12による分離を確認している。rhoへの閉制限の二重線は二被約枝が接する効果であり、成分の一般重複度ではない。

階数三適合条件、共通点の全完成環、有理正規化、三次切断Casimirの四検証器も、証明書生成と通常照合がPASSした。Macaulay計算では有理数上で全式を再構成し、分母が素数32003で可逆なことを確認した。選択した3003×3003小行列の行列式はJacobian条件で30475、適合条件で14038（mod 32003）となる。この非零値が標数零の階数下界を証明し、必要CI18の正規整性と中間上界29を支える。現行の全局所上界24は上記の全適合条件検証器と本文から得る。有限体での消失を標数零の階数上界へ読み替えない。通常実行でも選択小行列を再構成して行列式を計算する。

共通点q*では全126方向の重み分解、像107・軌道15・法4の直和、重み八までの全Jacobi、平方自由単項式idealとの両包含を検証した。全完成環・étale積分解・三枝から三つの大域成分への対応を独立に論理点検した。Euler外積縮約階数22/32/28は別実装の有理RREFでも一致し、新16成分の分離を確認した。この三枝の解析による全成分の下界は六であり、下記の追加成分を合わせた現在の下界は二十（21,17×2,16×5,15×12）である。有理正規化は全パラメータLie恒等式と有理行列ODEの一意性による証明を併用し、三標本では全チャート多項式の有限引戻しも照合した。この検証器はJ一致の十分性を扱い、全必要性と有限群は全同型の新検証器・本文で決定する。Casimir検証器は保存した全Euler係数を再現入力に用い、全パラメータJacobi、Pfaffian、三次切断線形系、alpha=F dG−3G dF、pi(alpha)=0を再計算する。大域有理関数と一般葉への移行も独立点検した。全尽性・包括的新規性・形式証明・外部査読は未実施であり、既存全検証器を今回一括再実行したという意味ではない。

有限同型・全中心・成分認証に関する四つの検証器は、証明書生成と通常照合を実行した。kernel_moduliでは全GL2共変性と有限群生成を計算し、全自己同型の尽性は本文の基底幾何の復元と併用する。casimir_fieldではQ[t]上の三つの二次曲線行列式を再計算し、全有理中心と一般葉への移行を独立に論理点検した。affine_nonintegrableでは五族の全Jacobi、全六法の三次初期ideal、冪所属、Artin長15、稠密二族の全Jacobi微分rank105を再計算し、一般重複度5≤m≤15の上界と下界を別々に証明する。cubic_thicknessでは全パラメータ二次補正と非零三次障害を確認し、全完成環(t³)は相対形式的一意性による二包含から証明する。四検証器はいずれもSingularを必要としない。

相対Artin環、加法群固定族の全同型、rho族の全接層・共鳴交叉、四つの十五次元成分の葉に関する四検証器も、証明書生成と通常照合を実行した。Artin上の全Jacobi解と次数毎Hilbert上下界、有限型étale写像による一般開への拡張、全同型の正常化群による必要性、全パラメータ恒等式と像消去の一意性、全有理中心と一般葉閉包への移行を独立に論理点検した。こちらもSingularは不要である。既存全検証器の一括再実行、形式証明器・外部査読は未実施である。

九次元成分の一般商と一般全局所環、一次二成分の全安定化、五様体の最初の三障害について、新しい四検証器の証明書生成と通常の全再計算・照合はPASSした。群作用の有限部分・商の全定義域、Hessian pencilから正規整完全交叉へ進む幾何証明を別担当も読解監査した。局所環検証器はSingularの独立な標準基底でも第四jetとcompact三法環の長さ10を確認した。第四jetから全環へ進む相対Nakayamaと実H8×商一変数の保持は本文の証明を併用する。全pivotの非零開はr=1を含まないため、この証明書だけから旧指定点r=1の唯一成分性は主張しない。計算上の除外を真の特異値とは同一視しない。独立監査は局所環の全逆元追跡、実H8×rのétale座標、相対Nakayama、有限自由10元基底、socle次元3まで完了し、別の20単項式計算でも自由基底の消去行列式−Dを確認した。主原稿の要約・方針・ノート間の主張と適用範囲も別担当が点検した。これらは形式証明器による検証ではない。

全被約33成分の統合定理は `thm:fourfold-full-reduced-classification`。全点を最高次数4・3・2・1以下で覆い、全rank≤2分類も併用する。相異性は各構成時の不変量と一般次数・階数・軌道次元で確認した。C11は一般最高次数二であり、次数別の成分数は8,5,16,4。独立した担当者も全被覆・例外・次数配分・七新成分の分離を点検した。

Gaussian三次の全チャート・五例外、非Gaussian三次の全特殊値・B4境界、R1全族、アフィン全帰属には既存の五検証器を用い、五本とも証明書生成と通常の全再計算・照合がPASSした。非Gaussianの全パラメータ被覆では、Smith不変因子、階数例外とpivotだけの例外、局所化環上のideal一致、r=1/4と二次無理比率への特殊化、proper incidenceとB4全境界の包含を別担当も読解監査した。R1の全三法計算とcube全四族の通常照合は別担当も実行し、正確恒等式と全族包含の論理を点検した。A7,vertは別実装で全56方向・全128式・全正四法idealの一致を再構成し、乗算行列から極大idealの冪の次元11,10,6,1,0、Hilbert(1,4,5,1)を確認した。固定最高項の長さ、指定横断切片の長さ、全成分の一般重複度を区別する。形式証明器と外部査読は未実施である。

既存affine_classificationとzero_branch_membershipの計算内容は変更せず、証明書の未帰属を示す説明を、別の全帰属検証器への参照へ更新した。これは算術部分の再計算と区別する。


四次開の被約八成分、純三次の被約三成分と新E9、Θ7のR2/R3全局所環と新Z8、アフィンrank4の被約二十三成分について、新しい四検証器の通常全再計算がPASSした。証明書を持つ三検証器は生成と通常照合の双方を実行した。四次・アフィンは別担当も通常実行し、三次・零共変量の全局所環は親側でも通常実行した。全既存検証器の一括再実行ではない。

四次の全被覆では、A≠0の正規化、Pの単純根がAの根でない全消失次数の補題、evenの五閉族、単純根の三根基ideal、P=u⁵/u³v²とLの全型を独立点検した。二つのtransvectantから別に組んだ14×10行列でも、全小行列式の根と正確階数を確認した。アフィン分類では、三単根S3、二重根の重複した跳躍点、三重根五成分、非退化定数項の直交補空間からの共通因子、型をまたぐ非包含を独立点検した。

三次の全成分性、三次商によるD_Cとの分離、全G安定化μ3とλ~±λ、B5のLevi飽和の稠密性と全低次fiberの双数環も別担当が点検した。五根の射影変換の探索は順序付き三点像60通りであり、実ループ回数も確認する。各根基生成元の三乗所属とnilradical全体の三乗零を区別する。

`verify_fourfold_quartic_ten_component.py`、`verify_fourfold_quadratic_classification.py`、`verify_fourfold_rank_four_local.py` は、証明書生成と通常の全再計算・照合が全てPASSしている。前者の再生成は `--write-certificate`、後二者は `--write` を使う。純二次三切片の理想計算にはSingular 4.4.1を使用した。全既存検証器の一括再実行ではない。

一次二成分については、証明書生成と通常照合がPASSした。別担当が128独立Jacobi二次式を明示微分する密行列計算でも、全階数47・G軌道7・全法2・独立二次障害3を確認した。実G作用による形式的七変数積分解、全像消去後のNakayamaによるI=m²、Pfaffian支持による二成分の区別、modularベクトルのS3安定化からGa×μ2を得る論理も独立に点検した。全四次21模型は証明書JSONの読出しを使わず、毎回全98式・transvectant・純冪fiberを再生成し、作成担当と別担当の通常実行がPASSした。

冪零・零共変量の新二検証器も `--write` による生成と通常照合がPASSした。零共変量にはSingular 4.4.1を用い、終了コードだけでなく成功標識とエラー出力不在も確認した。冪零型の四新7成分では、別担当が全56方向の接7・H軌道7を再計算した。G軌道はA/B/Dで7、Cで6である。最高二次部分のLie表示が一意であること、Aの最高階数4とB/C/Dの最高階数2、後三者の相異なるρ不変量による分離、Cの一般スカラー同型がλ=μとなる重み比較も独立に点検した。固定最高項fiberの分類は全rank4尽性を意味しない。Θ7のR2/R3の全成分帰属には別途全局所環の計算を用い、R1全族のC3_9への包含はR1検証器と本文で決定した。

冪零fiberの全被覆・全残余ideal・交差二枝の全パラメータ退化を公表節とコードで独立点検し、一般最高共変量が非零冪零であるrank4全成分が正確四つという帰結も確認した。零共変量では、全Grassmannian/Borelチャートの被覆、単位minorとSchur補、Gaussian基点の正則性と正重み収縮、Θ7の五幾何的素と冪零指数4、Θ16の指数3、Θ22の全idealとC10退化を別担当も点検した。新四次成分Q7についても、別担当が全56 Jacobi階数49・G/H軌道7・安定化Lieと非零Pfaffianを独立に再計算した。さらに元の全128 Jacobi式へ直接代入し、異なる単項式順序lexでA=0の半単純・冪零二fiberのideal一致を再確認した。L=0点の既知成分への退化恒等式、非零二点の同一G軌道への帰属、有限成分も含めた全安定化群Gaと全非零スカラー倍のG同型、A=0層の尽性の論理も独立に点検した。

10次元成分について、別担当が全コードと証明を読み、通常検証器も独立に実行した。全二法方向の正則列から全局所次元を抑える論理、全Q[s]上の核・像恒等式、一般法環のm³=0から長さ4を得る全形式環の論理を点検した。Pfaffian支持による部分群の復元、一般同型(s,λ²)、安定化自明、有理性も係数比較で点検した。新三八次元成分の全Jacobi微分・軌道は、別の既存Euler模型から独立にも再計算し、全接8・G軌道7・H軌道8が一致した。

純二次分類は、三切片の幾何的素性、idealの両包含と根基五乗の包含、全六成分への退化と非包含を独立に点検した。半単純五直線の全パラメータ小行列式・全ての根の検査、Gaussian八変数恒等式と定数写像の単射性、全低次fiberの多項式正規化も確認した。22変数模型は、全105式の保持、cの冪だけを分母とする可逆操作、第七二次残余を捨てないこと、特殊定数層を残す相対収縮を点検した。22変数の全展開・最小素分解、一般rank4成分の尽性、包括的な新規性確認、形式証明器による検証・外部査読は未実施である。

## 数学的計算

Python 3.12.16、SymPy 1.14.0で実行。既存の成分性のコードはPython標準ライブラリのみ。
固定族の有理関数体上の全パラメータ計算にはSymPyを使う。
C_25,6の全パラメータ三次jetにはpython-flint 0.9.0を使う。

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
python3 scripts/verify_nonlinear_rank_four.py
python3 scripts/verify_pure_exhaustiveness.py --singular Singular
python3 scripts/verify_mixed_finite_stabilizer.py
python3 scripts/verify_quadratic_branches.py --singular Singular
python3 scripts/verify_mixed_high_weights.py
python3 scripts/verify_nonreduced_component.py
python3 scripts/verify_mixed_fixed_directions.py
python3 scripts/verify_mixed_low_weights.py
python3 scripts/verify_mixed_branch_a.py
python3 scripts/verify_mixed_branch_b.py
python3 scripts/verify_mixed_fixed_atlas.py
python3 scripts/verify_mixed_isolated_point.py
python3 scripts/verify_mixed_center_b.py
python3 scripts/verify_mixed_center_b_retractions.py
python3 scripts/verify_mixed_fixed_pencils.py
python3 scripts/verify_mixed_pj_relative.py
python3 scripts/verify_mixed_pj_cubic.py
python3 scripts/verify_mixed_pj_integrated.py
python3 scripts/verify_mixed_pj_half.py
python3 scripts/verify_mixed_pj_half_standard.py
python3 scripts/verify_mixed_pj_half_boundary.py
python3 scripts/verify_mixed_pj_half_two_component.py
python3 scripts/verify_mixed_pj_half_one_component.py
python3 scripts/verify_mixed_pj_half_two_thickness.py
python3 scripts/verify_mixed_pj_half_four.py
python3 scripts/verify_ga3_fixed_chart.py
python3 scripts/verify_mixed_pj_seventh_local.py
python3 scripts/verify_mixed_pj_seventh_probe.py
python3 scripts/verify_ga3_seventh_degeneration.py
python3 scripts/verify_abelian_generic.py
python3 scripts/verify_mixed_isolated_borel.py
python3 scripts/verify_mixed_rank_six_thickness.py
python3 scripts/verify_linear_section_restriction.py
python3 scripts/verify_v5_reduced_union.py
python3 scripts/verify_linear_section_codim2_zero.py --singular Singular
python3 scripts/verify_linear_section_nonzero_fiber.py
python3 scripts/verify_linear_section_v5_families.py
```

`verify_torus.py` は有理数上で核関係、Jacobi idealの9生成元との一致、lex Gröbner基底、12枝、位数10の置換安定化群、Pfaffian因数分解、Casimir、cyclic Gaussian点の係数1/2、軌道次元20を検算する。実行済みでPASS。

`verify_components.py` は整数多項式として全Jacobi恒等式と必要な偏極恒等式を確認し、素数65521上の非零小行列式を再構成する。保存済み `certificates/components.json` との完全一致を実行確認した。一般Gaussian点の計算を含め約40秒。

| 成分 | Jacobi小行列次数 | 行列式 mod65521 | 族＋軌道小行列次数 | 行列式 mod65521 |
| --- | ---: | ---: | ---: | ---: |
| standard | 225 | 29922 | 27 | 3691 |
| gaussian | 226 | 40810 | 26 | 21847 |
| single_arrow | 227 | 35039 | 25 | 17197 |
| disjoint_arrow | 227 | 52238 | 25 | 23923 |

非零の剰余は整数行列式の非零性を証明する。Q上の階数の上界は本文の族の次元と接方向から得る。有限体でのrank値だけに依存する上界ではない。全成分の尽性は検証していない。

証明書の再生成は `python3 scripts/verify_components.py --write-certificate`。通常の検証では上書きせず、defaultの照合モードを使う。JSON内の行列添字は0始まり、原稿の行列添字は1始まり。

`verify_bd_components.py` はA4のadmissible maps全33個を列挙し、採用した17代表についてCartan縮約条件、全self/mixed Jacobi、族・軌道・Jacobi微分の小行列式、中心化群の正則性、D5支持による相違、一般階数を検証する。rank4の6代表については族全体の最高Pfaffianの全三次偏極を検証する。さらにCG点のJacobi、軌道次元23、接空間次元26、軌道＋スカラー方向24を検証する。接空間の下界には26個の独立な有理核方向と整数の零関係を使う。保存済み `certificates/bd_components.json` との完全一致を実行確認した。

同スクリプトの証明書再生成は `python3 scripts/verify_bd_components.py --write-certificate`。再計算は標準ライブラリだけで行い、証明書の18入力（17成分とCG点）についてCartan条件をFractionで確認する。全33候補についての成分性を主張するものではない。各小行列式の値は主原稿の表とJSONに保存している。

## 成分・同定・全成分への還元

v0.5までに、既存8本の正常終了と、証明書を持つ7本の保存JSONとの完全一致を確認済み。Bring成分・純構造・純20次元成分・可換冪零成分・26次元階数4成分・25次元階数4成分の6本も実行し、保存JSONとの完全一致を確認した。これらはPython標準ライブラリのみを用いる。Heisenberg全固定スキームのideal分解もSingular 4.4.1で実行し、保存JSONとの完全一致を確認した。計15本を実行確認済みである。既存8本は以前の実行確認、追加7本もv0.5段階での実行確認であり、形式証明とは区別する。

| 検証コード | 確認する内容 |
|---|---|
| `verify_heisenberg_families.py` | H5固定基底12個、Jacobi二次式23個、両純部分のHankel idealとのQ上の一致、四つの五次族の全Jacobi係数、orbit24/family26/Jacobi226の小行列式、一般階数、二つの最大BD点のGaussian/反転Gaussian帰属、Rが一般にはPoissonを保存しない反例 |
| `verify_cg_deformations.py` | CG順逆の次数5多項式族、全パラメータJacobi係数、純性、基点接空間26と軌道23、法方向の重み−5,0,5、一般軌道24 |
| `verify_cg_heisenberg.py` | q(z)=1+z⁵/3を用いた両符号の対角共役式、分母を除いたQ[z]の全係数一致、純五次族の負の転置による一致 |
| `verify_elliptic_component.py` | 二つの純楕円族の全相互括弧、成分性の小行列式、P4と双対P4による純性、Q[a,b]上のČech/Massey公式の全係数比較 |
| `verify_borel_reduction.py` | 三点の正次数付き基底、全Q上の線形Jacobi階数、負根群スライス、94/42/38の残存変数と重み分布 |
| `verify_genus4_component.py` | Bring曲線の整数モデル上の23 Jacobi恒等式、有限体点でのorbit24/family26/Jacobi226の非零小行列式、一般階数6、既存21成分との差、Gaussian基底の2-torsion表示・射影恒等式、Tateの5-isogeny商の係数一致 |
| `verify_pure_structure.py` | 1024/224型の重複度、P4への射影と反例、最小twistの全5階数の根基、14・12次元族、H5射影行列、両純階数6模型の正確な接空間26、9変数Pfaffian=detの全係数恒等式 |
| `verify_pure_twenty.py` | 純20次元成分の全相互Jacobi、開軌道20、一般階数4、純接空間20・全接空間80/38、混合2方向への延長 |
| `verify_nilpotent_component.py` | Ga⁴安定化群、6方向のcompatible族、orbit20/family26、18法方向の40二次障害、30所属恒等式と31824部分集合による局所上界26、一般階数6 |
| `verify_rank_four_component.py` | 六パラメータ族の全12変数Jacobi/Pfaffian恒等式、G＋族の微分26、sample Jacobi226/orbit22、非零4次Pfaffian、Q(κ)上で二つの6次元法方向を交換する有限安定化元 |
| `verify_rank_four_twenty_five.py` | 五パラメータ二次族の全11変数Jacobi/Pfaffian恒等式、G＋族の微分25、局所化した二次障害の上界5を19逐次所属恒等式と18564部分集合で検証、sample orbit22/Jacobi225/非零4次Pfaffian |
| `verify_heisenberg_decomposition.py` | 12平面、4五次錐、Bring錐の再構成、Q(ζ5)からQへの降下、正確なideal両包含、g飽和、51式のモデル代入、全136対のscheme交わりHilbert級数 |

各証明書は同名のJSON（`certificates/`）にある。再生成は各スクリプトの `--write-certificate`。通常は上書きせず照合する。

Heisenberg全分解の検証には `Singular` をPATH上に置くか、`--singular /path/to/Singular` で指定する。Python側は標準ライブラリのみを用い、Singularの `primdec.lib` と正確な標準基底計算を実行する。一時出力は自動で削除される。Bring錐の素性は原稿の完全線形系と飽和の証明を併用し、Hilbert級数一致だけに依存しない。

可換冪零成分の次元証明書はSingularで発見したが、通常の検証にSingularは不要である。30個のideal所属恒等式を全て展開して確認する。指定標本の接空間次元30は有理数上の一点の計算であり、一般非被約性を主張するものではない。

三つの局所問題の方程式は次で生成できる。出力先は任意の一時ディレクトリでよい。

```sh
python3 scripts/verify_borel_reduction.py \
  --write-slice-equations /tmp/gr25-slices \
  --eliminate-pure-slices /tmp/gr25-slices
```

消去前の全係数式は三つとも生成済みで、mixed/純W_-/純W_+について5656/5274/5656個。純二つの高次消去も実行済みで、42変数は906生成式・233594項、38変数は1085生成式・195049項、両方とも最大通常次数6となる。大きな展開出力は再生成できるため追跡しない。コード中のsector名 `pure_plus` は最高ウェイトλのW_-側、`pure_minus` は最高ウェイトμのW_+側に対応する（Cauchy対合の符号とは逆）。本文・研究方針ではW_-/W_+を使う。

**混合94変数idealの完全な高次展開・最小素分解・全成分の尽性は未完成。** 純42・38変数の全面的なGröbner分解は未実行だが、純部分の被約成分の尽性は `verify_pure_exhaustiveness.py` の小さい模型の計算と本文の幾何的証明で決定済み。D20はC_nil・C_4・C_25,4・C_25,4^nlに真に含まれる。906/1085式は定数係数の線形関係を除いた生成系であり、Gröbner基底や最小生成系ではない。

## 純尽性、三つの追加成分と局所スキーム

次の6本は保存JSONとの完全一致を実行確認した資産である。現在の変更に対する再実行対象は、下記の法錐・最低次数・二つの階数6成分の4本とする。既存コードの全てを今回再実行したという意味ではない。原稿の論理点検と形式証明器による検証を区別する。

| 検証コード | 今回確認した内容 |
| --- | --- |
| `verify_pure_exhaustiveness.py` | 純−階数4模型のJacobi階数96・軌道11・法19、25二次式89項、SingularによるI2=A∩Nの双方向包含（標準基底76/45）、純＋階数4模型の接空間26、階数2三軌道と二つの階数4への一次族 |
| `verify_nonlinear_rank_four.py` | 五パラメータ有理族の全11変数Jacobi/Pf6恒等式、標本orbit22/族25/Jacobi225、Pf4=456、二つの5変数有理グラフによる局所上界、旧族との正規化群商での階数8対≤7、両族の一般安定化群の単位成分Ga² |
| `verify_mixed_finite_stabilizer.py` | 次数6族の全13次数のJacobi係数、cocharacter恒等式、基点orbit24/族25/Jacobi227、非零Pf4=-50、t=1のPf6恒等0とorbit＋scale25、射影開軌道 |
| `verify_quadratic_branches.py` | D20開軌道点の18変数40二次障害を再計算、指定七素idealの交わりK、二つのLaurentグラフの飽和一致、I2⊂KとKの42標準基底各4乗∈I2、全42順序付き対の非包含。二次障害錐の根基は6次元3枝＋5次元4枝 |
| `verify_mixed_high_weights.py` | 最高二次数の13方向と二次補正を再生成、48二次式＋15三次式の全Jacobi ideal、根基19生成元の各3乗の所属恒等式、四線形枝への恒等代入、平方自由単項式idealの四成分、f²非所属・f³所属による閉制限の位数3冪零元。四指定標本の全Jacobi接空間・G/H軌道・Pf6恒等消滅・非零Pf4も確認。Python標準ライブラリだけで検証 |
| `verify_nonreduced_component.py` | q_nrの全Jacobi、全微分rank224・G軌道22・G×scale軌道23・接空間28、5法方向、13二次障害と二つの5×5乗法行列の一致、全35三次単項式の所属、Hilbert関数(1,5,2)と横断長さ8、Pf6恒等0とPf4=90。通常検証はPython標準ライブラリのみ |

純19変数idealと二次障害錐七枝の検証にはSingular 4.4.1を用いる。非線形25次元成分の通常検証はPython標準ライブラリだけで完結し、別途行ったSingular飽和次元5の検査を証明の入力にしない。

23次元成分に沿う全Poissonスキームの一般非被約性と重複度8は、表の有限計算に、主原稿 `thm:nonreduced-component` の群作用による形式的分離とNakayamaの証明を組み合わせて得る。二次障害の台や一標本の接空間だけによる推測ではない。横断5変数における全三次式の所属が高次idealを二次idealそのものへ確定する。一般開軌道上で大域的な積の自明化は主張しない。

Singularの `sat` と `sat_with_exp` の返り値を区別する。4.4.1では `sat(I,H)` 自体がidealであり、`sat(I,H)[1]` は最初の生成元だけになる。現行コードは `sat(I,H)` または明示的にリストを返す `sat_with_exp(I,H)[1]` を使う。Singularは `ERROR` 後も処理を続け終了コード0を返し得るため、Python側で成功標識とエラー行の不在を確認する。

純＋の117変数rank≤2スキームから(ac,bc)への消去は今回未再実行。再開に必要な入力だけを `notes/pure_exhaustiveness.md` に保持し、確定した純尽性定理の入力にはしていない。


楕円族の境界計算は `python3 scripts/verify_elliptic_component.py --boundaries` で再現できる。指定6点の有理数上の接空間次元26,26,26,32,32,36を実行確認した。幾何学的なtheta group同定、Borel退化、負根群の多項式積分解は原稿の証明を入力とし、数値計算だけの結論としない。

## 法錐の固定方向と二つの階数6成分

2026-12-06に次の4本を通常モードで実行し、保存JSONとの完全一致を確認した。全てPython標準ライブラリのみ。法錐のBorel固定点定理による尽性保証と、各族の成分性の論理も独立に点検した。既存21本を全再実行したとは報告しない。

| 検証コード | 厳密計算と証明への入力 |
| --- | --- |
| `verify_mixed_fixed_directions.py` | 全Jacobi階数146、H軌道12、94法基底、四単純正根の同時作用階数87、U_+不変空間7次元、T0指標の重複度1,2,2,2、各固定方向族の全Jacobi恒等式。全混合成分の射影法錐が四族に交わる結論は本文のBorel固定点定理の証明を併用 |
| `verify_mixed_low_weights.py` | 元240変数5656式から低次数7変数閉部分を再生成。283式・6015項・次数4〜12、全式がDeltaで割れること、Delta³の5項所属恒等式、Delta²非所属をQ上で検証。探索時のSingularに依存しない |
| `verify_mixed_branch_a.py` | 3パラメータ有理族の分母払い後の全Jacobi係数、接26/G・H軌道22/族微分25、二・三次障害零と四次d⁴の係数16875/32、rank6、一般安定化群の単位成分Ga²、A³a全体包含の共役・トーラス式。独立な補空間による四次障害と有理族全Jacobiの再検算も行った |
| `verify_mixed_branch_b.py` | 全21変数ansatzのJacobi234係数行と26式の全行空間一致、4パラメータ有理族の分母払い後の26恒等式、接27/G22/H23/族微分27、Pf6=32、A³b全体包含。v0.8では全族のE15不変性を全パラメータ係数で追加検証し、別標本のG/H軌道23/24と合わせて一般軌道23/24、一般安定化群の単位成分Gaを決定 |

低次数閉部分の式は `python3 scripts/verify_mixed_low_weights.py --write-equations /tmp/gr25-low-weights.json` で再生成できる。一般の94変数idealの完全展開や最小素分解を実行済みとは扱わない。C_25,6の一般重複度4には、四次障害に加えて以下の全パラメータ三次jetを用いる。全境界・特殊軌道の分類は未完成。

## 実際の代表族による全混合成分の捕捉

次の4本と `verify_mixed_branch_b.py` は、保存JSONとの通常照合を実行確認した既存資産である。捕捉定理と群作用の代表選択の論理も点検済み。以下に記す追加計算の検証時に、以前の全検証を再実行したという意味ではない。

| 検証コード | 正確な計算と証明への入力 |
| --- | --- |
| `verify_mixed_fixed_atlas.py` | 元240座標の四cocharacterに対する全非負重み、零重み方向、実際のLie微分との一致、四線形族の全自己・相互Jacobi。全成分との実際の交差は本文の法錐・縮約の証明と併用 |
| `verify_mixed_isolated_point.py` | q+B2のJacobi階数155、接97、G/H軌道13、239横断方向の正次数、84法変数の次数別個数18/48/18、339二次障害。標準成分への包含と生成式次数上限10は本文の行列退化と標的ウェイトの証明と併用 |
| `verify_mixed_center_b.py` | Q(τ)上の全Jacobi階数168と最大小行列式、τ=0,1,−1,∞の有理数上の厳密階数、安定化Lie代数・正規形の外積恒等式、Poisson階数、Q(c)上の相対法70次元と冪単作用階数58・12固定指標。全G軌道分離は内在的な旗と行列式比の証明と併用 |
| `verify_mixed_fixed_pencils.py` | 四A1族と六点の全Jacobi、群作用の模型の一致、Q(t)上の核恒等式・最大小行列式とgcd、全有理例外点と5s²−9s+1の二次体での正確な階数、全G/H軌道次元とPoisson階数の層。代表の被覆性は二次形式とベクトルの正規形の証明と併用 |

最初の2本はPython標準ライブラリのみ、後2本はSymPy 1.14.0を用いる。四pencilの六つの有理標本は独立な有限体計算とも一致したが、この標本照合を有理関数体上の上界や全パラメータの証明の代わりにはしない。

系 `cor:mixed-five-pencils` は、五つの実際のA1族と八点で全混合成分を捕捉する。二次元固定族の有限比率と無限遠をP1の軌道パラメータにまとめる場合は、P1＋四A1＋七点となる。これらの代表での全高次局所成分は未分解であり、接空間が一定の開部分でも局所枝が一定とは結論しない。一般比率での12相対固定方向と三つの実際のA7への縮約は、その14次元飽和閉包を含む成分だけに適用する。

## 共通21次元冪零族への縮約と中央方向

v0.9の次の5本は、証明書生成・通常照合の双方でPASSを確認した。
本文のétale作用写像、法錐上の非零関数と縮約後の非消滅、次元の上下界、
二つの冪零族の相違の証明も点検した。qJ節と反例弧、PJの通常三次jetの必要十分性、二つの17次元軌道閉包と18次元への拡大は独立の監査でも確認した。

| 検証コード | 正確な計算と証明への入力 |
| --- | --- |
| `verify_mixed_center_b_retractions.py` | Q(c)上の252次minor、相対238座標での三cocharacterの全非負重み・各零7座標、全Jacobi零、正次数分布。四21次元族の標本の全接・G/H軌道・族微分、Poisson階数、二つのN族の全安定化Lie代数と交換子、総像・共通核を厳密計算。次元上界と一般値・相違は本文の旗の議論と併用 |
| `verify_mixed_pj_relative.py` | Q(u)上の全法56基底、冪単8作用、同時階数47、9不変方向と三指標。両端の全非負重みまたは唯一の負軌道方向、15/12次元固定空間の全Jacobi恒等式。全Wの重み−1〜11、Y接の非正方向被覆、正相対236基底と像180階数、全56法重みを再生成。通常次数≤18の全多項式模型は本文の正重み消去証明を併用。一般族を含む成分だけに適用 |
| `verify_mixed_isolated_borel.py` | qJの全84法方向、8冪単作用と10不変方向、全239スライスの二cocharacter、二A7の全Jacobi。中央二変数の全次数12までの計算からideal=x(x−2y)(x,y)^2を両包含で検証。具体的Poisson弧の一次中央方向と、二次に現れる7追加法座標の2χ指標も確認 |
| `verify_mixed_pj_cubic.py` | 全2χ核8・3χ核0、91三次残差・1462項、Q(u,v)上の係数8/拡大9、30個の9次minorのgcd、三候補と無限遠のQ(u)線形系。候補三方向の全Jacobiをt³まで復元。全91式の係数辞書roundtripも検証。通常三次jetを分岐弧の法錐排除と混同しない |
| `verify_mixed_pj_integrated.py` | 二族の全Q[u,t] JacobiとPf6、t指標同次性、Q(u)でG/H=17とduの軌道表示、標本の全接41/44・階数4。全安定化Lie7、導来列・下中心列・中心2・導来代数の中心化子、compatible中心外積と微分18、追加標本のG17/H18・全接41/44を再計算。18次元H軌道閉包の同定は外積線の非自明指標と併用し、四21族の非包含はproper incidence像と本文のLie代数の証明を併用 |

孤立代表の検証はPython標準ライブラリのみ、他はSymPy 1.14.0を使い、PJ三次jetの最大公約数にはpython-flint 0.9.0も用いる。
この5本における四つの21次元族の全接60/61/65/64は指定標本での値である。A2/A3については以下の追加検証と一様上界により一般値65/61も決定した。N24/N13については標本値のままである。
中央閉切断の根基を全法錐の方向排除へ使えないことは、全Jacobiを満たす弧で確認した。
各21次元族を通る全局所枝、中央方向の全高次枝、特殊比率だけを通る成分は未決である。通常三次jetの可能方向は三点と決定したが、ramifiedな法錐方向をそれらへ限定していない。二つの実際の族から17次元軌道閉包を得て、その一般全接空間は41/44と確定した。開軌道は四21族すべての外であり、17次元閉包自体は中心外積による18次元H軌道閉包に真に含まれるため全成分ではない。18次元閉包も後続の実際族に真に含まれるため全成分ではない。Lie代数による四族との分離は独立の密行列計算でも監査した。

## 正重み切片・標準成分への同定と一般可換族

現行の検証資産は次の通り。以下の各検証器で証明書生成・通常照合の双方がPASSした。補助点の四次計算も全8法変数から再生成して照合した。通常照合でも入力から式を再生成し、保存した結論だけを読むものではない。

| 検証コード | 正確な計算と証明への入力 |
| --- | --- |
| `verify_mixed_pj_half.py` | 半中央点の正規化・全安定化Lie代数・全23法表現と5不変方向。全正9法変数の像補正と全Jacobi、四生成式との両包含、五素idealの交わりとのidealそのものの一致。五枝の全接・軌道・族微分・階数。最大A7の全パラメータGa4固定恒等式、P1/P2の全4安定化行列のQ[a,b,c,d,z]恒等式と一般独立性、標準退化の標本との一致。全P0〜P3の標準包含は本文のH軌道上界・横断性を併用 |
| `verify_mixed_pj_half_standard.py` | P0/P1/P2/P3四標本への二次Cartan退化の全係数恒等式・全Jacobi。P0/P3は全接27から滑らかさ・唯一性を得て、全枝包含を既約性と併用。P1/P2は全接28・全7法の唯一二次式a1z、法重み0の6方向と1の1方向、全局所次元27。全枝包含や高次尽性とは区別 |
| `verify_mixed_pj_half_boundary.py` | P1/P2標本から出る二つの実Poisson直線、正指標・全Jacobi、非零点のG21/H22・全接27、全5法二次idealが平方一本であること、局所上界26。全非標準成分の実点捕捉と唯一27次元成分は本文の零切片正則性・弧の縮約を併用 |
| `verify_mixed_pj_half_four.py` | P4標本の全4法方向を積分する有理族、分母払い全Jacobi恒等式、全族共通Ga3の18Lie恒等式・全行列積零、G21/H22・族微分26・Jacobi階数226・rank6。全局所環正則26と新成分の分離は本文の幾何的証明を併用 |
| `verify_mixed_pj_half_two_component.py` | 型(2,3)のGa³を全族共通に固定する三次四変数族、36単項式の全Jacobi恒等式、全5法二次ideal(d²)、H22+4微分26、固定48空間の全接16・正規化群軌道12、正直線との明示共役。Borel不変25次元線形包の全不変性と第一基点の非零剰余も検証。基点と別標本のG21/H22・全接27・rank6。全成分性と型(3,3)からの分離は本文の次元論と一般安定化群を併用 |
| `verify_mixed_pj_half_one_component.py` | 第一境界点の12次元固定模型と全Jacobi12式の双方向係数包一致、七座標消去と二次関係、有理再parameter化の全式・原点正則性・法微分det、全5法二次平方、H22+4微分26、Ga³型(2,3)。第二成分との分離はtwo検証器のBorel安定25次元線形空間とproper incidenceを併用 |
| `verify_sixfold_local_completion.py` | 60方向の圧縮表示・53有理係数から次数34のηを再構成し、全[Φ,η]=0、全[Φ,Φ]=0、原点rank22/26/27、全Jacobi225、自己括弧の非零余像を確認。形式逆関数定理と組み合わせs1のC[[26,d]]/(d²)・唯一性・一般重複度2、r1の正確二成分を得る |
| `verify_mixed_pj_half_two_thickness.py` | 保存した次数10・104単項式・1556 B係数の多項式ηを入力とし、全[F,η]=0を直接確認。原点の第五法方向との一致、H22+四族+ηの階数27を検証。全二次平方との形式逆関数定理からC[[26,d]]/(d²)・唯一成分・一般重複度2を得る。外部CAS・探索jet不依存 |
| `verify_ga3_fixed_chart.py` | Ga3全固定空間の次元40、指定24基底・正規化群に関する不変性、全Jacobiと14二次式のideal一致、自由14座標からの全有理恒等式、q4共役・分母非零・H込み微分26。全40固定問題の分類はしない |
| `verify_mixed_pj_seventh_local.py` | 第七中央点の全26法基底、7次元冪単安定化代数、全36二次障害、根基八枝の両包含を支える所属恒等式・素性・非包含。全高次局所枝の八成分分解ではない。実際の不変A4とA7の全相互Jacobi、軌道＋A7微分25、rank6標本 |
| `verify_mixed_pj_seventh_probe.py` | 補助点q30の全8法変数・222像方向から四次までの初期式を再生成し、その根基を(x5,x6,x7)と決定。全局所次元上界27と実族による下界25を得る。三変数を高次消去した全形式idealの決定とは異なる |
| `verify_ga3_seventh_degeneration.py` | Q[r,t]上の有理族を14自由座標から再生成。全14式、44B係数の分母消去、分母(r−280)²(t+1225)(t+2450)、t分子次数5、全Jacobiとt=0で直線q+r(q30−q)への一致を直接確認。直線全体・E_(1/7)の新26成分帰属を証明し、q30局所下界を26へ改善 |
| `verify_abelian_generic.py` | A2/A3の全15次元線形族の相互Jacobi、一般全接65/61・相対44/40の重み別階数と一様上界。正規化した第一成分の全9係数についてPf=tr K+2δ−1、四次外冪の対称成分Γ=J−AJAᵀを恒等確認し、階数低下の代表でも全4Pfaffian消滅と非零2/6階数を照合。最大階数の旗復元・Jordan型による同型分類は本文の証明を併用 |

全て有理数上の計算であり、SymPy 1.14.0とpython-flint 0.9.0を使う。通常照合にSingularは不要である。新26次元成分の全法有理積分・次元上下界・一般安定化群と既知成分との分離は独立にも点検した。弧の最大重み/消失次数による実点捕捉、étale横断と法錐の対応、正重み像変数の有限多項式消去は本文に証明し、独立の論理点検も行った。A2/A3の一般軌道のW(D3)判定・一般全接65/61・相対44/40変数と次数上限7も独立に点検した。全相対idealは未展開・未分解であり、除外した特殊パラメータの局所枝は別問題である。

## C_25,6の全形式環と一般重複度4

`verify_mixed_rank_six_thickness.py` を生成・通常照合の双方で実行しPASSした。Q(t,c)上の六線形系（大きさ24、3、35、7、36、14）を毎回解き、合計116個の有理係数の原点正則性、固定補空間への所属、d³までのa⁰・a¹・a²の全九Jacobi恒等式を確認する。新しい三次jetを、三つの被約パラメータまで全次数3に切り詰めるものと混同しない。

演算にはpython-flint 0.9.0と `scripts/rational_functions.py` を使い、浮動小数点や有限体への特殊化を用いない。約5MBの再生成可能な係数式は追跡せず、`certificates/mixed_rank_six_thickness.json` に固定基底、係数ハッシュ、原点値と四次障害を保持する。通常実行でも全式を再生成して恒等式を検査し、ハッシュだけの照合にはしない。旧 `verify_mixed_branch_a.py` も通常照合を再実行した。

別の検算でも全116係数の補空間所属・正則性と全九Jacobi恒等式を確認した。主原稿 `thm:mixed-rank-six-thickness` の法座標を保つグラフと形式解の一意性がI6⊂(d⁴)を与え、既存の非零四次係数16875/32が逆包含を与える。この論理を独立に点検した。従って完成局所環はC[[u1,…,u25,d]]/(d⁴)。一般重複度4には、被約台の正則性・唯一成分とHilbert–Samuel加法式を併用する。全境界での同じ厚みは主張しない。

## 線形切断の全延長とV5の非被約性

`verify_linear_section_restriction.py` は全252方向から標準五様体・四様体の接性条件をQ上で構成し、接空間141/91、制限核15/35、Euler制限階数126/56を検証する。Bottの全重み・Weyl次元、核とJacobi標的の公式も再生成する。全核の基底を保持し、Euler延長の非零Jacobiと、別のPoisson延長への核補正を全多項式恒等式として確認する。五様体の零fiberでは全15核方向のJacobi二次式と対称5×5行列の2×2 minorsが同じ50次元空間を張ることを双方向のQ上の包含で確認する。これは零fiberの全schemeのideal一致である。固定超平面の群による三軌道分類は、rank4交代形式の固定群の推移性を使う本文の幾何的証明による。

`verify_v5_reduced_union.py` はPython標準ライブラリだけで、35 Plücker二次式の独立性、MayanskiyのAff平面への制限階数6、六式の非零小行列式、根基の二次部分30次元を確認する。この検証器単独ではJacobi標的23次元という上界を一次文献から用い、二次冪零元の下界7を得る。下記の全係数計算を合わせると正確7となる。全Jacobi idealの分解・全nilradical・原点以外の非被約性を計算したものではない。

両方とも証明書生成と通常照合を実行してPASS。Euler・Bott–Koszul・V5の証明を点検し、四様体の反例は別のSymPy行列式実装でも接性・同一制限・非零Jacobiを確認した。形式証明器は使っていない。通常実行は同名の `certificates/*.json` との照合であり、再生成時だけ `--write-certificate` を付ける。

## 全延長ファイバーとV5の同変障害

新しい三検証器は証明書生成・通常照合を実行し、いずれもPASSした。通常照合でも全係数を再構成して計算し、結論の記録だけを読むものではない。SymPy 1.14.0、python-flint 0.9.0を使用する。

| 検証器 | 確認する正確な主張 |
| --- | --- |
| `verify_linear_section_codim2_zero.py` | 全35核基底から304次元のJacobi二次式を構成。追加五座標の全15積のideal所属、30変数商の224二次式を確認。Segre–Veronese素idealと交差族の素idealの交わりにJacobi idealが含まれ、逆向きは全nilradical生成元の全二積が元のidealに入ることを検証。交差族の指定座標での飽和の両包含・有理四パラメータ表示・次元も確認。全nilradical四乗零は本文の二段階の平方零論証による。指定二点で全接次元6/7、商接次元6/4、交差族のrank4、固定Yの群のLie次元8と交差族の軌道次元4を検証 |
| `verify_linear_section_nonzero_fiber.py` | 全15核を保ったCartan三パラメータ族の全Jacobi係数包と普遍74式との両包含をQ上で確認。九例外点を全て含む分類は係数表と本文の消去を併用。非Cartan例では10線形消去後の全9式とのideal一致を確認し、中国剰余定理で非連結fiberを得る |
| `verify_linear_section_v5_families.py` | Euler像の全Jacobi idealと35 Plücker二次式の両包含、内在的Jacobiの正確23次元、二sectionの差rank3。全ambient方向から核60を再構成し、同変補正の最高重み空間1/3/3と全七パラメータを保持。被約和の30二次式を法とした必要式の係数包は全36次元で1を含む。短い四線形＋一二次の矛盾も確認 |

余次元2の検証にはSingularを使う。`--singular /path/to/Singular` で実行ファイルを指定でき、今回の実行版は4.4.1。必要な `elim.lib` を含む標準配布を用意する。再生成可能なGröbner基底や中間出力は追跡せず、生成コード、入力ideal、基底選択、ハッシュと検証結果をJSONへ保持する。素性は本文のSegre–Veronese表示と飽和有理chartの証明を併用し、次元だけから推論しない。

独立な有理数監査では、余次元2の35基底の値と偏微分を直接評価して440行のJacobi行列を作り、階数304と追加五座標の全15積の所属を再確認した。評価行は全係数式の線形結合なので、この所属は大域ideal所属の証明を支える。全fiberの一様次元上界、零点での形式的非滑らかさ、超平面零fiber全点での非平坦性の論理も独立点検した。新三検証器以外の既存全検証器を今回一括再実行したという意味ではない。

V5の独立監査では、KoszulとClebsch–Gordanによる表現分解、同変分裂の七方向の完備性、被約標的の二次idealの取り方、局所sectionの微分への移行を点検した。五つの必要式の係数・非零値を照合し、証明書のunit identityをPythonのFractionだけで再合計して定数1を確認した。余次元2の交差族の素性は、f飽和・局所化の自由四座標・二根による漸化式解の三段階を別途点検した。余次元2の四次元成分について、開軌道上の同変冪零加群の局所自由性、完成環の連続分裂、接次元差3から一般重複度4を得る論理も独立点検した。これらは形式証明器による検証ではない。

## 組版

```sh
latexmk
```

共有実行環境で複数のTeX処理が動く場合は、LuaTeX-jaの共有フォントキャッシュの更新によるlatexmkの再実行を避けるため、repo直下から次のように作業別のキャッシュを指定する。

```sh
mkdir -p build/texmf-var build/tex-cache
TEXMFVAR="$PWD/build/texmf-var" TEXMFCACHE="$PWD/build/tex-cache" latexmk
```

主原稿は `papers/poisson-gr25.tex`、出力は `build/poisson-gr25.pdf`、SyncTeXもbuildに置く。LuaLaTeX、latexmk、BibTeX、日本語フォントを含むTeX Live / MacTeXが必要。`.latexmkrc` と `.vscode/` はresearch-hubの設定を参照した。主原稿にprogram magic commentを置かない。

v0.34のL/V定数交叉・全正規化、大域syzygy、x4軸の全局所上界20を統合した主原稿は、LuaLaTeX・BibTeX・latexmkで473ページへ組版した。最終ログに未解決参照・引用、Overfull/Underfull、文字欠落はない。表紙・目次・導入と追加四節の全掲載頁を含む20ページ（1,5,9,13,21–23,198–201,205–206,299–305）を最終PDFから画像化し、数式・表・改頁に支障がないことを確認した。全945ラベル・1155参照、45文献キーを静的に照合し、重複ラベル・未定義参照・引用、変更したMarkdownの参照切れはない。実行環境のLaTeX 2026-11-01とnameref 2023-11-26の組合せでは、label定義をkernelへ戻すnameref警告一件が残る。参照・リンク先は解決しており、この警告を警告なしとは報告しない。作業別のTEXMFVAR/TEXMFCACHEを使った最終latexmkは正常終了した。PDFとSyncTeXはbuildへ出力しGitでは追跡しない。VS Code UIでの操作は未確認。
