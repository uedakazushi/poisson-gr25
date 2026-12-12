# S2/S4交叉の全局所環と非Gorensteinな厚み

2026-12-12 / v0.65

## 確定した主張

六S型の標準表示 [Q4(t,a)](fivefold_s_torus_moduli.md) の `t=-1,a≠0` は、一つの14次元H軌道をなす。この軌道の全点で

\[
\widehat{\mathcal O}_{\mathcal P(Y_5),Q_4(-1,a)}
=\mathbb C[[s_1,\ldots,s_{14},r,z,j]]/(jr,jz,z^2).
\]

全126方向の完成環であり、固定部分や有限jetだけの主張ではない。通過する大域成分は正確に `C^{S,2}_{15}` と `C^{S,4}_{15}`。両被約成分の完成全体は正則15次元である。

| 項目 | 正確な値・式 |
| --- | --- |
| 全次元・接次元 | 15・17 |
| 準素分解 | `(jr,jz,z²)=(r,z)∩(j,z²)` |
| simple S2 / double S4 | `(r,z)` / `(j,z²)` |
| 被約環 | `C[[14,r,j]]/(rj)` |
| nilradical | `(z)`、平方零、零化ideal `(j,z)` |
| nilの加群 | 被約S4上自由階数1 |
| 深さ・CM型 | 15・2。Cohen–Macaulay、非Gorenstein |
| Hilbert–Samuel重複度 | 3 |
| 埋込associated prime | なし |
| 二被約枝の通常交叉 | `C[[14]]` |
| 二primary成分の通常交叉 | 同じ `C[[14]]` |

[S3/S4・S4/S5](fivefold_s_intersections.md) の `(rz²)` 型と比べ、被約交叉と一般重複度は同じだが、全接次元、CM型、primary交叉の厚みが違う。

## t=±1 の全有限安定化群

第四族の二つの特別値 `t=−1,1` では、全ての `u≠0` に対して全 G 安定化群は S、全 H 安定化群は `S⋊μ2` である。有限成分の Poisson 倍率は −1、S の被覆パラメータへの共役作用は `(s,v)→(s⁻¹,v)`。証明は原稿の `cor:fivefold-s4-special-full-groups`。

`ι=√−1` と置くと、分裂を与える射影位数2の代表は

- t=−1：`η₋=diag(1,−ι,ι,1,ι)w`。
- t=1：`η₊=diag(1,ι,ι,1,−ι)wU24(2u)`。

両者とも `η²=−I5`、`η*Q4(±1,u)=−Q4(±1,u)` を、記号変数 u を残した全 Euler 恒等式として検証する。Poisson 倍率 −1 と組み合わせれば H の有限生成元となる。

尽性には、両層で全 Lie 核が正確 Lie(S) であること、全 transporter が normalizer に入ること、中央化群による標準化の一意性を使う。残余 Weyl 作用 `(t,u)→(1/t,−u)` とスカラー作用から、u≠0 では中央化群側の倍率1と Weyl 側の倍率−1の二通りに限られる。Lie 核だけから有限部分を推論していない。t=1 の全 Lie 計算と全二重完成環は [単純枝・二重枝の交叉節](fivefold_s_intersections.md) の `cor:fivefold-s4-t-one-double` に依存する。

## 証明と再現資産

十分な証明は [主原稿](../papers/poisson-gr25.tex) の `thm:fivefold-s24-full-local` と `prop:fivefold-s24-primary`。全固定39式を単元pivotで順次消去して、`j(c+i),j(d+m),Z²`、`Z=2c(d+m)-(c+i)(d+e)` を得る。全イデアルの両包含を計算する。

固定開は `c*i*(c-i)*(ci+j²)*(c+2i)*(2c+i)≠0`。ここでの全固定イデアルの等式と、全Poissonスキームの結論の適用範囲 `Q4(-1,a),a≠0` を区別する。代表 `a=1` では全126方向が11非零重み軌道・16固定・99非零重み像へ直和分解し、行列式は `-17280`。全T/G/Hは17/13/14。実群作用と同変陰関数法によって固定模型へ11平滑因子を戻す。

スカラー `σ` とトーラス指標 `χ=1/σ` の合成が `Q4(-1,1)` を `Q4(-1,σ)` に送る恒等式を全Euler係数で確認するため、標本だけの結果ではない。

- [検証器](../scripts/verify_fivefold_s24_local.py)：`python scripts/verify_fivefold_s24_local.py`。
- [証明書](../certificates/fivefold_s24_local.json)：全固定式、pivot列、座標変換、全126階数証明書、準素・小行列式・Artinian還元を保存。
- 検証器は標準Euler模型から再生成し、保存証明書との完全一致を比較する。Singularは不要。
- 有限群の追加検算は Q(i) 上の小さい独立関数で行い、核心の全固定chartと全局所環の検証はそのまま保持する。

## 未決の範囲

`a=0`、表示族外の境界、Sを持たない未知成分は扱っていない。この結果で大域成分数の下界[52成分](topics/fivefold.md)は変わらない。b*やq*の全環へ局所型を外挿しない。全S型の全境界や五様体の完全分類を主張するものではなく、包括的な新規性確認・形式証明器による確認・外部査読は未実施である。
