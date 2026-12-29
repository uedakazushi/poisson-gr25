# 四様体の再現手順

2026-12-30 / v0.104

## 六次元の Euler 支持

~~~sh
python scripts/verify_fourfold_euler_six.py
python scripts/verify_fourfold_euler_six_orbits.py
~~~

後者は [七層の成分帰属と同型](../../notes/fourfold_euler_six.md) に使う三形式の復元、残る群の作用、極限、Jacobi 恒等式を検算する。

[検証器](../../scripts/verify_fourfold_euler_six.py) は SymPy と既存の四様体の多項式演算を使い、線形消去、平方零条件の Gröbner 基底、三次小行列式、各型での存在と階数を有理数上で検算する。[七つの支持軌道](../../notes/fourfold_euler_six.md) の証明には射影中心の軌道の議論も用いる。

## Euler 三形式の支持

~~~sh
python scripts/verify_fourfold_euler_support.py
~~~

[検証器](../../scripts/verify_fourfold_euler_support.py) は SymPy と既存の四様体の計算を使い、随伴次数空間の56行列式、旗の条件、並進の式、二次式の制限を再計算する。別の証明書を要しない。[射影と既約交叉の証明](../../notes/fourfold_euler_support.md) も参照。

## 四次切片の二元五次形式

~~~sh
python scripts/verify_fourfold_quartic_high.py
~~~

SymPy で [上位48式と最後の共変量](../../notes/fourfold_quartic_high.md) を検証する。既存の四次切片の検証器を読み込む。別の証明書は必要ない。

## 非 Gaussian 三次補正の被約被覆

~~~sh
python scripts/verify_fourfold_cubic_cover.py
~~~

標準 Python で [線形代数による被覆](../../notes/fourfold_cubic_cover.md) の [証明書](../../certificates/fourfold_cubic_cover.json) を検算する。再生成には --write を付ける。

## 純二次と純三次の線形代数

~~~sh
python scripts/verify_fourfold_quadratic_cover.py
python scripts/verify_fourfold_pure_cubic_short.py
~~~

標準 Python で [二次の被覆](../../notes/fourfold_quadratic_cover.md) の [証明書](../../certificates/fourfold_quadratic_cover.json) と [三次の五つの核](../../papers/sections/fourfold-pure-cubic-short.tex) を検査する。前者の再生成には --write を付ける。

## 非零 modular 部分の十八の曲線

~~~sh
python scripts/verify_fourfold_affine_escapes.py
python scripts/verify_fourfold_affine_escapes.py --check-table papers/sections/fourfold-affine-arcs.tex
~~~

[標準 Python の検証器](../../scripts/verify_fourfold_affine_escapes.py) で [証明書](../../certificates/fourfold_affine_escapes.json) と [係数表](../../papers/sections/fourfold-affine-arcs.tex) を照合する。証明書の再生成には --write を付ける。

## Gaussian 最高項の全補正

~~~sh
python scripts/verify_fourfold_gaussian_lifts.py
~~~

[検証器](../../scripts/verify_fourfold_gaussian_lifts.py) は Python 標準ライブラリと同梱の基底関数を用いる。[証明書](../../certificates/fourfold_gaussian_lifts.json) の再生成には --write を付ける。全点の被覆に用いる論証と計算の境界は [短縮案](../../notes/fourfold_gaussian_lifts.md) に記す。

## 全成分の相異性と二次消滅式

~~~sh
python scripts/verify_fourfold_component_slices.py
~~~

Python 標準ライブラリだけで [全33成分](../../notes/fourfold_component_slices.md) の表示、切片による次元の上界、二次消滅式とその相異性を検算できる。再生成には --write を付ける。全点の被覆を使う箇所は [証明案内](../../papers/fourfold-proof-guide.md) を参照。

## v0.70 の追加検査

[第二交叉の二軌道](../../notes/fourfold_nine_e_local_iso.md) で重みごとの階数と係数変換を計算し、第一交叉では六軌道の接次元を検査する。

リポジトリ直下で通常実行すると証明書と照合する。再生成には各コマンドに `--write` を付ける。

    python scripts/verify_fourfold_nine_e_local_iso.py

## v0.68 の追加検査

最高次数三での二交叉の分離、同型不変量、第二交叉の七次元軌道における全環を検査する。

[検証器 fourfold_cubic_nine_local_moduli](../../scripts/verify_fourfold_cubic_nine_local_moduli.py) は通常実行で証明書と照合し、末尾に `--write` を付けると再生成する。

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_fourfold_cubic_nine_local_moduli.py
```

[再現手順の入口](../../REPRODUCIBILITY.md) に環境、通常照合と証明書生成、今回の確認範囲を記す。以下の計算・独立監査の記述は現行資産に対する既存の確認状態であり、今回全検証器を再実行したという意味ではない。コマンドはリポジトリ直下で実行する。

[課題別ノート](../../notes/topics/fourfold.md) と [全被約分類](../../notes/fourfold_full_classification.md) を参照する。全56方向の内在的Jacobiを用いる。全被約33成分の統合定理は原稿の `thm:fourfold-full-reduced-classification` であり、一つの検証器の出力だけから尽性を得るものではない。

| 目的 | 最初に使う計算 |
| --- | --- |
| 最高次数4の被覆 | `verify_fourfold_quartic_classification.py`、`verify_fourfold_quartic_nonzero.py` |
| 最高次数3と低次補正 | `verify_fourfold_cubic_classification.py`、`verify_fourfold_gaussian_cubic_fibers.py`、`verify_fourfold_cubic_boundary.py` |
| 最高次数2以下の帰属 | `verify_fourfold_quadratic_classification.py` と共変量別の補正、`verify_fourfold_affine_membership.py`、`verify_fourfold_affine_cube_membership.py` |
| 一般局所環・交叉 | `verify_fourfold_cubic_nine_local.py`、`verify_fourfold_cubic_nine_intersection.py`、`verify_fourfold_intersection_thickness.py` |
| rank≤2の尽性 | `verify_fourfold_rank_two_degree.py` から定数因子・純二次・低次補正の検証器へ進む |

## 三重根の二つの七次元軌道

```sh
python scripts/verify_fourfold_affine_cube_crossings.py
```

[検証器](../../scripts/verify_fourfold_affine_cube_crossings.py) と [証明書](../../certificates/fourfold_affine_cube_crossings.json) で両切片と局所交叉の計算を確認する。[主張と証明の範囲](../../notes/fourfold_affine_cube_crossings.md) は q₋ と q₊ の軌道である。生成と通常照合を行った。

## 通常照合のコマンド

着手課題に必要な検証器を選ぶ。これは一括実行を必須とする順序ではない。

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
python3 scripts/verify_fourfold_zero_branch_membership.py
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
python3 scripts/verify_fourfold_cubic_nine_intersection.py --singular Singular
python3 scripts/verify_fourfold_intersection_thickness.py
python3 scripts/verify_fourfold_ten_boundary.py
python3 scripts/verify_fourfold_closed_torsion.py
```

## 検証器の範囲

| 検証器 | 厳密計算と本文の証明への入力 |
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
| `verify_fourfold_cubic_nine_intersection.py` | p0で全56方向の接14・G7/H8、全六法と42像の直和、C10実二族とC3_9実族、全r Pfaffian恒等式を検証。七次までの全像消去と局所標準基底からHilbert(1,6,17,32,45,63,71,75)、初期根基(x3,x4,x5,x1*x2)を認証し全局所次元10。通常交叉は次の検証器と本文で扱う |
| `verify_fourfold_intersection_thickness.py` | U9 の二交叉。C10 の旗のグラフ、E9 の退化曲線と対称二乗の1023次元部分加群、交点での微分階数47、r=−1/2 の全48方向の局所消去と二つの切断長12,23を有理数上で検証。一般相対環の除外35因子で非零小行列式を有限体で認証 |
| `verify_fourfold_ten_boundary.py` | 四次十次元成分の全 q_s（s≠1）と q∞、[九次元境界](../../notes/fourfold_ten_boundary.md) の一般横断環を検証。Q(w) 上の五次消去と法101の七次消去から埋込長32・nil指数6を確認。 |
| `verify_fourfold_closed_torsion.py` | [p0 の四準素項](../../notes/fourfold_closed_torsion.md) に用いる全六法の有理数上での11次までの計算。各段の Koszul 関係と Jacobi 消去、ℓ の乗法核・ソクル次元9・六乗の247単項式を検証。本文の上下界と持上げにより閉点捩れ長22、全 nil 指数6を得る。 |

## 証明書と確認状態

四次十次元成分の九次元境界と八次元軌道の各検証器は `--write` による生成と通常照合を実行した。通常照合は上記のコマンドを使い、再生成のオプションは各CLIの `--help` で確認する。`verify_fourfold_quartic_ten_component.py` は `--write-certificate`、三次・Gaussian低次fiber・三次境界・零共変量の全局所環・アフィン分類・純二次分類・22変数模型は `--write` を使う。`verify_fourfold_quartic_nonzero.py` は全式を毎回再生成し、別途JSONを保存しない。`verify_fourfold_zero_branch_membership.py` はSingularを必要とせず、`--singular` 引数も受け取らない。

範囲表の計算には生成時と通常照合の確認がある。全33成分の統合では、最高次数4・3・2・1以下による全点の被覆、例外値、rank≤2分類、一般次数・階数・軌道次元による相異性を独立に点検した。C11の一般最高次数は二で、次数別個数は8/5/16/4である。全schemeの厚み・全特殊軌道の分類はこの被約尽性と別である。

四次では、A≠0の正規化、Pの単純根がAの根でない全消失次数、evenの五閉族、三根基ideal、P=u⁵/u³v²とLの全型を点検した。独立に構成した14×10行列の小行列式でも根と正確な階数を確認した。A=0の半単純・冪零fiberのideal一致は元の128 Jacobi式へ直接代入し、lex順序でも照合した。Q7の全接7・G/H軌道7、Ga安定化、全非零スカラー同型は全群の証明を併用する。

三次の全fiberでは、Smith不変因子、真の階数例外とpivotだけの例外、局所化環上のideal一致、r=1/4と二次無理比率、proper incidenceとB4全境界を点検した。五根の射影変換は順序付き三点像の全60通りを調べる。各根基生成元の三乗所属をnilradical全体の三乗零と読み替えない。

C3_9の一般局所環は、実H8×商一変数を保持する相対Nakayamaと全逆元追跡を併用する。全pivotの非零開はr=1を含まず、この証明書だけから同点の唯一成分性を結論しない。有限自由10元基底・socle次元3を独立監査し、別の20単項式計算でも消去行列式−Dを確認した。指定法切片の長さ10だけを一般重複度の根拠にしない。交点の七次初期idealから局所上界10を得る論理も独立点検済みである。

U9 の検証には Python、SymPy、python-flint を使う。`verify_fourfold_cubic_nine_local.py` の証明書の既約因子一覧を読み、`verify_fourfold_intersection_thickness.py --write` で `certificates/fourfold_intersection_thickness.json` を再生成する。二交叉の検証器は生成と通常照合、一般局所環の検証器は Singular オプションなしの通常照合を実行した。有限体での階数下界と一般相対環の自由性から標数零の全除外点を扱う論理、二交叉での通常交叉と r=−1/2 の準素分解は [本文](../../papers/sections/fourfold_intersection_thickness.tex) に示す。r=0 の [閉点捩れの検証器](../../scripts/verify_fourfold_closed_torsion.py) は同じ Python 環境で全式を再構成する。[証明書](../../certificates/fourfold_closed_torsion.json) には各段の列数・Koszul 関係を入れた後の次元・Jacobi 消去後の次元を記録する。高次での Hilbert 関数の決定と持上げの論証は [専用節](../../papers/sections/fourfold_closed_torsion.tex) にある。

アフィン分類では、三単根S3、二重根の重複する跳躍点、三重根五成分、非退化定数項の直交補からの共通因子と型をまたぐ非包含を点検した。R1全族・cube四族は全パラメータ恒等式による帰属である。A7,vertは独立実装で全56方向・128式・全四法idealを再構成し、乗算行列から極大ideal冪の次元11,10,6,1,0とHilbert(1,4,5,1)を確認した。一次二成分では別の密行列微分でも階数47・G軌道7・法2・独立二次障害3が一致する。

純二次では幾何的素性、ideal両包含と根基五乗の包含、全例外値・全低次fiber・六成分の非包含を点検した。冪零四成分のG軌道はA/B/Dで7、Cで6であり、Cの一般スカラー同型は倍率一致となる。22変数模型は全105式を保持し、cの冪だけを分母にする可逆操作と第七二次残余、特殊定数層を残す相対収縮を使う。全22変数idealの展開・最小素分解は未実行であり、現在の被約尽性は次数別の別証明による。

全完成環は有限jetだけの推測ではなく、本文の形式的積分解・Nakayama・正重み有限性を併用する。形式証明器・外部査読・包括的新規性確認は未実施。
