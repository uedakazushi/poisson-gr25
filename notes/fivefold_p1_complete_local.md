# P1の全局所環と第三の新S型成分

2026-12-14 / v0.67

## 確定した結論

P1=(1,−1,2,1,0,0) の全Poisson局所次元は15。全完成環は

`C[[s1,…,s14,u,v]]/(uv,v²)`

であり、被約枝は唯一の正則15次元枝である。大域的にも通過する成分は正確に新成分 `C15^(S,3)` 一つである。証明は [主原稿の対応節](../papers/sections/fivefold-p1-complete-local.tex)、特に `thm:fivefold-p1-complete-local-ring`。

この結果は有限jetの安定性によらない。全Jacobiを満たす直線と、実際の自己同型の有理族から作ったPoisson族がP1へ正則に延長することを、全Euler重みと有限の係数恒等式で証明する。

## 正則な出発点と新成分

`Q=4/7*(E45+E52+E82−E77−E95)+32/245*(E73−2E43)`、
`N=−4E45−2E52−2E82+E93` と置く。全直線 `Q+zN` はPoissonで、`S=ker(bρ)` に固定される。Qの全T/G/Hは15/13/14、H軌道とNの合成階数は15である。従ってそのH飽和閉包は、一般に被約・正則な真正15成分で、一般連結G安定化群はS。

全normalizerは座標x75の零・非零を保つ。本直線ではx75=0、旧S成分と新S1/S2の稠密表示族ではx75≠0なので、一般安定化群の共役と構成可能開の交叉を使って別成分性を証明する。単一標本の非共役だけによる分離ではない。

## 実有理退化の構成

行列h、Xは主原稿と証明書に保持する。hはωを保ち、XはそのLie代数に属する。

- `g(t)=(I+tX/2)*(I−tX/2)^(-1)` は原点で正則な実自己同型族。
- `B(t)=(1−3t/49)*g(t)^*(Q−2tN/49)` は全パラメータでPoisson。
- `λ(t)=diag(1,t,1,t,1)` の実射影Euler作用は `E_i↦t^(w_i)E_i`、全126方向で `−2≤w_i≤2`。
- `Γ_i(t)=t^(1−w_i)*((h^−1)^*B(t))_i` と置く。

B(t)=Q+tR+O(t²)で、R=−3Q/49−2N/49+L_XQ。全Euler外積表示の直接微分とチャートLie微分を独立に照合する。変換後Qの重み2成分は零、重み1部分と変換後Rの重み2部分の和は正確にP1になる。

残余O(t²)には外側のtが掛かり、逆作用の極は高々2なので、Γの残余はO(t)。従ってΓは正則でΓ(0)=P1。source側の横断係数−2/49は非零であり、固定したQの軌道だけを退化させる議論ではない。Cayley族の二次係数も計算すると、P1でのΓの一次微分の全二法成分は正確に(1,−3/7)で、H軌道に横断する。次元下界にはP1が15成分に属することだけでも十分である。

raw exterior actionと実射影作用を区別する。λのsimilitudeはtなので、実作用はraw式のt倍。証明書・本文では上の成分ごとの重み公式を正本として余分なtの曖昧さを除く。

## 全環・交叉・境界

既存の全二法障害 `(3x+7y)(x,y)` は全局所次元を15以下に抑える。実15成分の包含から次元15が確定し、既存の条件付き全環認識を適用する。これにより残る高次障害が全被約曲線を消す可能性を排除した。

新S3成分の通常定数交叉は全W0。七線形等方方向と五評価方向の微分が、Qの評価点(2,3,5,7,11)でrank10となることから優越性を証明する。全定数収縮と被約成分idealの消滅を使い、有限標本の下界だけで交叉を推測しない。

境界トーラス `diag(s,s,1,s^−1,s^−1)` とPoissonスカラーs²により、P1からb*へ全Euler多項式収縮がある。さらにdiag(1,s²,s⁻¹,1,s⁻²)によるb*→p_a収縮とp_a≃p_oの全Euler共役を確認した。従ってb*,p_a,p_oの三点に新S3成分が通る。[全六枝の尽性](fivefold_s45_boundary.md)により、b*の全通過成分はSp1・Torus・Ga・S3と14次元二成分の正確六つで、各被約成分の完成全体は一つの正則枝である。p_a,p_oの通過大域成分と被約形式枝は[正確七つ](fivefold_pa_rays.md)である。b*の全Poisson完成環は次元15・重複度13・深さ13である。[全接錐と準素分解](fivefold_bstar_cone.md)では、P1軸が四埋込素の一つの台となる。

S4/S5を含む [全S固定分解](fivefold_s_fixed_decomposition.md) と [短根の十五次元成分](fivefold_ab_component.md) などを合わせ、[認証済みの大域成分](topics/fivefold.md) は200個である。一般階数四の196成分中少なくとも180成分がq*を通り、Q000を含むものは少なくとも152個、全W0を含むものは137個である。[旧S成分](fivefold_brho_constants.md) はq*で正確に二つの形式枝を持つ。他の成分と合わせ、全被約形式成分数は少なくとも220である。五様体の全尽性は未決である。

## 再現と次の課題

```sh
python scripts/verify_fivefold_p1_complete_local.py
```

[検証器](../scripts/verify_fivefold_p1_complete_local.py)・[証明書](../certificates/fivefold_p1_complete_local.json)はmainの入力のみを用いる。新S1/S2の[ノート](fivefold_s_torus_components.md)と、全normalizerの証明を併用する。生成・通常照合と独立点検の実施状況はREPRODUCIBILITY.mdへ記録する。形式証明器による認証ではない。

b*におけるS3の全正則15次元完成と他の五成分との全交叉は [S3境界](fivefold_s3_boundary.md)、六枝の尽性とS4/S5・旧Cbrhoのb*非帰属は [六枝定理](fivefold_s45_boundary.md) による。全S固定16方向39式の被約17成分・飽和8成分は [全固定分解](fivefold_s_fixed_decomposition.md)、六S型の一般同型・全群・商体は [一般モジュライ](fivefold_s_torus_moduli.md) で決定した。六S型の五つの非零交叉層は [二node](fivefold_s_pair_local.md)・[二重交叉](fivefold_s_intersections.md)・[S2/S4](fivefold_s24_local.md) で全環を決定した。b*の全九法環の準素分解は十項である。[零境界pencil](fivefold_s_zero_boundary.md)の全群・同型・接共鳴層は決定したが、その全局所idealとその他の特殊層の群・葉は未決である。
