# 純126次元部分の構造と最小twist

2026-12-06 / v0.4。証明の正本は `papers/sections/pure-structure.tex`。
このノートは再開に必要な判別法と未解決箇所をまとめる。

## 確定した構造

- `prop:projective-poisson-projection`：W_+への射影は、Gr(2,5)上の任意のPoisson構造をP(V)上のPoisson構造へ送る。余接空間Hom(V/L,L)の任意3元に共通核があり、2-plane Uを選んでGr側の余接空間に入れることが証明の要点。
- 逆は偽。a=ρ(H1)∧ρ(H2)に対しη=a+Raは純W_+でP(V)上Poissonだが、Gr側のJacobi係数はJ012=z0²z3−z0z1z2。
- `thm:pure-jacobi-comparison`：純W_-のJacobi二次生成空間は1024型、純W_+では224型＋1024型。Sym²W_-内の1024型の重複度1から、転置後の1024条件は一致する。
- スキームとして −θ(Pois(X)∩W_+)=(Pois(X)∩W_-)∩Pois(P(V*))。従って転置は純＋から純−へは常にPoisson性を保つ。逆向きや全Wに対する対称性は成立しない。

## CG純成分の外にある点

σ=ρ(E11)∧ρ(E12)+ρ(E13)∧ρ(E14) は純W_-のPoisson構造。
双対P4上では

\[
z_1\partial_0\wedge\partial_1+z_2\partial_0\wedge\partial_2+
z_3\partial_0\wedge\partial_3+\partial_1\wedge\partial_2
\]

となり、Jacobi係数J012=−2。
従ってσはCG成分C_-の外にある。
軌道次元14、純W_-内の接空間次元20、全W内の接空間次元80をQ上で確認。
この点を通る純20次元成分D20は本文 `thm:pure-twenty` で構成した。
D20を真に含むmixedな22次元以上の族が `prop:pure-twenty-mixed` にあり、D20は全Poissonスキームの成分ではない。
証明書は `verify_pure_twenty.py` と `certificates/pure_twenty.json`。

## 因子分解可能な最小twist族

μ:Sym²V⊗Λ²V*→W_- は150→126、核は随伴24。
μ(v²,φ∧ψ)=ρ(v⊗φ)∧ρ(v⊗ψ) と偏極で定義する。

非零q,sについてμ(q,s)がPoissonとなる必要十分条件は、rank q=1、またはrank q=2,3かつs(im q,V)=0。
rank q=4,5では非零sなし。因子分解可能なPoisson軌跡の被約部分は、14次元の族F14（q=v²）と12次元の族F12（s可分解、im q⊂ker s）の二成分。
これは因子分解可能な軌跡だけの分類である。

q=e1²+…+er²に正規化した10個のs変数のJacobi二次式の階数は、r=1,…,5で0,44,49,49,49。
その三次倍の空間は0,210,219,220,220次元。
r=2,3では禁止変数を含む全三次単項式がidealに入り、r=4,5では全三次単項式が入る。
この有限な有理数計算で根基を確定する。固定q上の非被約構造を被約分類と混同しない。

F12の点q=e1²+e2²+e3²,s=e4*∧e5*は軌道次元12、純W_-内の接空間次元26。
この族のC_-への包含は、この証明書だけでは決めていない。

## Heisenberg射影行列

入力座標順を(c1,c2,b10,b11,b12,b13,b14,b20,b21,b22,b23,b24)、
出力を本文のe+基底のP4像に取ると、射影は

\[
\tfrac12(c_1+b_{11},c_2+b_{22},b_{12},b_{13}+b_{23},b_{14}-b_{21},b_{24}).
\]

六つのVeronese座標へは本文のM_+^{-1}を続けて適用する。
P4側の既知Heisenberg固定Poisson分類からGr側の全固定部分を調べる際に使える。
P4側のJacobi条件だけではGr側の1024型条件を尽くさない。

## 再現と次の課題

`python3 scripts/verify_pure_structure.py` は、character重複度、反例の全Jacobi係数、Q上の接空間、qの全5階数、H5射影行列を再計算し、`certificates/pure_structure.json`と照合する。標準ライブラリのみ。

1. D20の一般点で残るmixedな法方向の障害を調べ、D20を含む全Poisson成分を同定する。純20次元成分の構成自体は解決済み。
2. 純−1024型条件に双対P4の224条件を追加した部分と、追加条件を満たさない枝を分け、42変数idealの素分解を進める。
3. 純＋ではP4 Poisson分類に1024型条件を追加する。一般のP4 Poisson構造がGrへ持ち上がるとは仮定しない。
4. F12のC_-への包含、F14を含む純成分と既存mixed成分の交わりを決定する。

本節の構造定理と因子分解可能な族の分類は、既存文献の完全分類の引用ではなく、本文の証明と有限計算による結果である。先行性の包括的確認は未了。
