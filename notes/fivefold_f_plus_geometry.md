# F+族の共通アフィン模型・有理中心・全アフィン葉

2026-12-08 / v0.42

## 確定した結果

`q_+(t)` は [F+局所模型](fivefold_f_plus_local.md) の唯一のEuler曲線を使う。
全 `t≠0,1` で、標準アフィンチャート全体は同一のPoissonアフィン五空間に線形同型となる。
`r=t−1` と置き、座標を

```text
x=a, s=(rd+e+b)/t, B=b,
Q=[2r(d−e)−(r−1)b]/t, z=ra−c
```

とすると、非零括弧は正確に

```text
{x,s}=1, {x,B}=2B, {x,z}=2z,
{s,B}=−B, {s,Q}=Q, {B,Q}=z.
```

逆写像は `a=x, b=B, c=rx−z, d=s+(Q−B)/(2r), e=s−(Q+B)/2`。
Jacobianは `−2r/t`。パラメータ標本の一致でなく、全Q(t)恒等式である。

`z≠0` では `p=B/z, y=s−BQ/z` とすると、
`A4_(x,y,p,Q)×Gm_z` 上の非零括弧は `{x,y}=1, {p,Q}=1, {x,z}=2z` のみ。
二組の互いに可換な有理Darboux対があり、**全有理Poisson中心はC**。
この開の葉は `z exp(−2y)=κ≠0` のファイバーで、解析的にはA4、Y5にZariski稠密。

標準アフィンチャート内の残る全葉も確定した。

| 層 | 階数 | 全葉 | 葉のZariski閉包 |
| --- | --- | --- | --- |
| z=0, BQ≠0 | 4 | 層全体が一枚のA2×Gm2 | z=0 |
| z=B=0, Q≠0 | 2 | Q exp(x)=κ≠0、解析的A2 | z=B=0 |
| z=Q=0, B≠0 | 2 | B exp(−x−2s)=κ≠0、解析的A2 | z=Q=0 |
| z=B=Q=0 | 2 | 層全体が一枚のA2 | この層自体 |

Y5上の階数二退化スキームは `(z−2BQ,B²Q,BQ²)`。
座標環は `C[x,s,B,Q]/(B²Q,BQ²)`、被約支持は二つのA3。
平方零nilradicalはBQの類で生成され、交叉A2上で自由階数一である。
これはPoisson構造の**パラメータ空間**における一般二重成分とは別のスキームである。

## 大域群作用との関係と範囲

既存の一般H軌道14・成分15から、被約成分のH不変体の超越次数は1。
表示曲線上の一般のH同型類は有限集合になる。一方、全 `t≠0,1` は同じアフィンPoisson模型を持つ。
このため共通のアフィン模型を持つ族にも、一次元の大域H軌道のmoduliが残る。
個々の `t,t′` の同型条件を決定したという意味ではない。
H飽和の非空開は共通の有理模型を持つ。非零倍率λは稠密開の座標を
`(x/λ,y,p/λ,Q,z)` とすれば吸収できる。

`t=0` は既存F正共鳴で、全有理中心は
`C((a+c)/(2(a+2b+c)(b−d+e)))`。
従って今回の一般族とPoisson有理同型ではない。`t=1` は曲線の定義域外。
幾何の標準形は全 `t≠0,1` に有効だが、一般Ga²安定化・一般全平方零環は既存の指定開の結果である。
射影境界の全葉、成分境界の全軌道、全G/H安定化群と表示族の全同型条件は未決。

## 証明と次の一手

正本は [主原稿の該当節](../papers/sections/fivefold-f-plus-geometry.tex)。

- `prop:fivefold-F-plus-affine-model`：全線形標準形。
- `thm:fivefold-F-plus-rational-geometry`：中心の尽性と稠密開の葉。
- `prop:fivefold-F-plus-affine-leaf-strata`：全アフィン葉。
- `rem:fivefold-F-plus-rank-scheme`：階数退化スキーム。
- `cor:fivefold-F-plus-common-birational-model`：共通有理模型と残る大域moduli。

中心の尽性は `D=∂y+2z∂z` の有理定数体を計算する証明による。
互いに素な分子・分母は同じD固有値を持つ多項式であり、
そのような多項式はzの一単項式に限る。葉は全第一積分の連結ファイバーを直接表示する。
有限次数のCasimir探索で尽性を代用していない。

有理商には既存文献BGR17 Theorem 1.1を使用する。
[著者PDF](https://personal.math.ubc.ca/~reichst/dynamical-rosenlicht2.pdf) の定理本文を2026-12-08に確認した。
複素数上の被約既約成分への代数群H作用に適用し、一般軌道を商のファイバーとする。

次はこのアフィン同型を誘導する線形変換のうち、どれがY5の大域自己同型に延長するかを全Euler作用で判定する。
一般Ga²安定化の全normalizerを使う全G/H同型条件と、射影境界の葉は独立の課題として残す。

## 再現

```sh
python3 scripts/verify_fivefold_f_plus_geometry.py --write
python3 scripts/verify_fivefold_f_plus_geometry.py
```

[検証器](../scripts/verify_fivefold_f_plus_geometry.py) と
[証明書](../certificates/fivefold_f_plus_geometry.json) は全Euler Jacobi、全括弧、両逆写像、
Pfaffian ideal、全第一積分をQ(t)の厳密演算で確認する。
解析的連結性・稠密性、中心の尽性、有理商は原稿の証明に依存する。
組版・独立点検・GitHub反映の状態は全体の再現手順で別途管理する。
