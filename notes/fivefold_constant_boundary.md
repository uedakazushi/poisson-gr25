# Ω8の階数4全軌道とΞ6の境界

2026-12-14 / v0.66

定数係数A,…,JとΞ6⊂Ω8は [定数交叉](fivefold_e_zero_constants.md) の記法を使う。
証明の正本は [境界軌道の原稿](../papers/sections/fivefold-e-zero-boundary.tex)
（定理 thm:fivefold-Omega-rank-four-full-orbits）。

## 1. 全群による分類の範囲

**Ω8のrank4定数点の全G共役・全H同型・L同値は一致する。**
水平半単純、水平非零冪零、水平零の間に同型はない。
既存の半単純層のκ族・特殊軌道に、次の表示を加えることでrank4全体を尽くす。
水平非零冪零のrank2三軌道も分類するが、水平零rank2全体の分類は残る。

非半単純層では安定化単位群のユニポテント根基がGa5より大きくなる場合がある。
従って半単純層での根基そのものの同定は使わない。
全二次Lie3方向の単射性から安定化単位群をU⋊Lへ入れ、根基内でU=Ga5が
唯一の連結可換5次元部分群であることを共通核の次元で証明する。
この一意性が非連結元を含む全transporterをN_G(U)へ制限する。

## 2. 水平非零冪零層

\[
N(z,\gamma,h)=ea\wedge eb+z\,ea\wedge ee+
\gamma\,eb\wedge ee+h\,ed\wedge ee.
\]

| rank4正規形 | パラメータ・同値 | 全G軌道次元 |
| --- | --- | ---: |
| N(0,1,1) | 一軌道 | 10 |
| N(1,0,κ) | κ≠0、κ=κ′だけが同値 | 8 |
| N(0,0,1)=N* | 一軌道 | 8 |

rank2はN(0,1,0),N(1,0,0),N(0,0,0)の3軌道で、全G次元は9,8,7。
この正規形がΞ6に入る条件はz=γ=0である。

## 3. 水平零層

Bmix=((D,E),(F,G),(H,I))とν=(E−F,G−H)を用いる。
rank4条件はrank Bmix=2。
ν≠0ならν=(1,0),J=0とし、f(T)=a3T³+a2T²+a1T+a0から

\[
B_f=\begin{pmatrix}
a_0&(a_1+2)/3\\ (a_1-1)/3&a_2/3\\ a_2/3&a_3
\end{pmatrix}
\]

を作る。残余作用はf(T)→ℓf(r+T/ℓ)であり、独立なスカラー倍をさらに割らない。

| fの正規形 | 条件・重複 | 全G軌道次元 |
| --- | --- | ---: |
| T³+αT+β | (α,β)≠(1,0)、(α,β)∼(α,−β) | 8 |
| T²+β | βは完全不変量 | 8 |
| αT | α∉{0,1,−2}、αは完全不変量 | 7 |
| 1 | 一軌道 | 7 |
| 0 | 一軌道 | 6 |

ν=0では二元三次形式の「三単根／二重根と単根」とJ=0/1の組合せによる4軌道。
全G軌道次元は順に7,8,6,7。三重根はrank4条件から除かれる。

## 4. Ξ6のrank4部分は4軌道

正確な代表はq*, N*, R_c, R_lである。ただし

\[
R_l=(ea\wedge ee-eb\wedge ed)/2,\qquad
R_c=R_l+ec\wedge ee.
\]

全G軌道次元は9,8,8,7。
rank4部分に限る閉包関係はq*→N*→R_lとq*→R_c→R_lの二経路で尽くされる。
中二軌道は同じ次元で相異なるため、相互の退化はない。
各辺には全パラメータでrank4を保つ明示多項式曲線がある（原稿の系）。
Ξ6=closure(Lq*)であり、これらはq*からの退化先であって、逆の捕捉方向ではない。

## 5. 再現と残る課題

[verify_fivefold_e_zero_boundary.py](../scripts/verify_fivefold_e_zero_boundary.py) は全残余作用、
除外条件、共通核、全15 Lie方向の軌道rank、四退化曲線を再構成する。
全群還元と軌道の尽性には本文の群論を併用する。

rank4 Ω8の軌道分類を、全Poissonスキームの成分分類やq*捕捉定理へ読み替えない。
次は [q*の全33相対模型](fivefold_qstar_local.md) の局所枝との対応、既知成分の定数交叉の比較、
Ω8外の定数層と水平零rank2層を扱う。

## 全定数点からq*への捕捉判定

全W0の点qについてcl(Hq)∩W0=cl(Gq)∩W0=cl(Lq)であり、q*∈cl(Hq)の必要十分条件は **q∈A*∩D(ΔK)** である。Δ=B²−4AC、ν=(E−F,G−H)、K=ΔJ+Cν1²−Bν1ν2+Aν2²、A*はMの三列を二元二次形式として読んだ共通P1零点の存在条件である。A*は既約8次元。det Mと三resultantは集合を定義する。正確な素idealは別の七生成（三次1・四次6）であり、[捕捉閉集合の正規化](fivefold_constant_capture_reduction.md)で決定した。同所でSegre(P1×P5)錐×A1による正規化、導手I2(M)、特異台dim6、q*での二つの正則8次元枝の6次元交叉も証明する。全Poissonの局所枝とは区別する。

半単純五正規形では、必要十分条件はh≠0かつ(x=y=0またはz=w=0)。捕捉可能な全G/H軌道はq(θ,1,0,0,1)（θ∈Cで同値はθ一致）、q(1,0,0,0,1)、q*で尽くされる。特にQ000はrank4でもq*へ退化しない。Ω8のrank4全軌道中では後二軌道だけが捕捉可能であり、一般Pκや非半単純層からの逆向き捕捉はない。

証明は [全定数捕捉](../papers/sections/fivefold-qstar-capture.tex) の `thm:fivefold-qstar-full-constant-capture` と `cor:fivefold-captured-constant-orbits`。全Gの別チャートを通る退化は原点評価の連続性で扱い、必要性はétale水平正規化と形式曲線の付値から得る。検証器は [verify_fivefold_qstar_capture.py](../scripts/verify_fivefold_qstar_capture.py)。

この結果により、一般点評価を任意のrank4定数へ縮約するだけでは未知成分捕捉を証明できない。実際、[一般階数四の十四次元成分](fivefold_a3b_component.md) は定数交叉がV(Δ)であり、成分内で構造・評価点を動かしても捕捉集合に入らない。Fの定数交叉V(Φ)はA*全体を含む（[E/F交叉](fivefold_ef_constants.md)）。
