# 四様体：新しい四次十次元成分と一般重複度四

2026-12-07 / v0.21。証明の正本は `papers/sections/fourfold-quartic-ten-component.tex`。
主定理は `thm:fourfold-quartic-ten-component`、一般同型は
`prop:fourfold-quartic-ten-isomorphism`。

## 確定した結果

`L6=span(Theta1,Theta0,Theta2,Theta6,Theta11,Theta7)` は全相互Jacobi零の六次元線形空間。
Euler表示では `Q0∧Λ²<Q1,Q2,a,b>`、`Q0=ac−b²,Q1=ad−bc,Q2=bd−c²`。
`P=Stab(Q0=0)` は `<∂d,f,h,z>` の四次元群で、L6を保つ。

全Poissonスキームに、次の新しい一般rank4全成分がある。

```
q_s = Theta1 + Theta0 + Theta11 + s Theta7
C10,4 = closure(G·L6) = closure((G×Gm)·{q_s})
```

- 次元10、被約成分は有理的。
- 一般G軌道8、一般安定化群は自明。一般全接は12。
- 全スキームの一般横断Hilbert関数は `(1,2,1)`、長さ4、従って一般重複度4。
- `Pf(q_s)=(1−s)(ac−b²)^3`。`s≠1` はrank4、`s=1` はGaussian境界。
- `lambda q_s` と `mu q_t`（s,t≠1）がG同型である必要十分条件は `s=t` と `mu=±lambda`。

L6の係数を `A Theta1+B Theta0+C Theta2+D Theta6+E Theta11+F Theta7` とすると、
全Pfaffianは `(BE+CD−AF)Q0³`。
`A E≠0` で二つのユニポテント作用によりC,Dを零にでき、

```
Bprime = B − (C−D)^2/(4E)
Fprime = F − (C+D)^2/(4A)
s = A Fprime/(Bprime E)
lambda^2 = E^5/(A^2 Bprime)
```

が一般二不変量である。
rank4点の退化因子の支持から移動したQ0が復元されるため、`G×^P L6→C10,4` は一般に単射。
`G/P` はP1と三つの並進で有理4次元、全空間はその上の階数6束なので有理性が従う。

## 成分性・厚みの根拠

q2では全56方向のJacobi微分rank44、H軌道9、sを加えた族微分10。
全2法の二次idealは `(2y²−z²,yz)` で正則列となる。
全局所次元は高々10、実族が次元10を持つので全成分である。

一般厚みは一標本だけから推論しない。全Q[s]上の多項式法基底

```
N1 = Theta15−Theta3+s Theta10−3 Theta13−3 Theta9+Theta14
N2 = (s−1)Theta21+2(s+1)Theta4−4s Theta16
```

と明示多項式像補正etaにより `dJ_q(eta)=s J(N1)+4 J(N2)` を全128式で確認。
族10方向とN1,N2が一般に全12核を張り、全法二次rankは正確2、
二次idealは `(4y²−s z²,yz)`。一般には全三次式を生成するため、関数体上の全法形式環は長さ4。
滑らか十変数との完成局所環の積表示は主張していない。

q0についても全H法3変数で二次初期式 `y²,yz` と真正な三次初期式 `z³` を確認。
同じ障害式の二次項を先に消してから三次式を得ており、任意の三次斉次部分を初期式に読み替えていない。
全局所次元10まで分かるが、q0通過成分の唯一性と境界の全完成環は未決。

## Gaussian境界と残る問題

`q_1=Q0∧(Q1−b)∧(Q2+a)` はGaussianで、全接次元は17。
一般接12からの跳躍はこのGaussian境界で起きる。全交叉の厚みは未決。

従来のquartic四成分C4,D_A,D_B,D_Cは全成分の尽性ではない。
`Theta0+Theta11` はTheta1の並進が作る三次四空間の外にあり、
rank4でも三次残余を零にする正規化は一般にできない。

純三次の全12方向はTheta1とSchouten可換で、純三次Jacobiは独立8式。
`Theta0+Theta11` は純三次rank4点であり、これにTheta1を加えたものがq0。
[純三次の被約分類](fourfold_cubic_classification.md) は正確三成分を与え、本成分に含まれるB5と新E9を与えるB4を区別する。純三次の全primary分解は未決であり、本成分性の証明の入力にはしない。
[全四次21変数模型](fourfold_quartic_classification.md) は全98式まで再生成できる。
rank4開では、本成分への所属と二次残余のSym2成分零・Sym6成分非零純冪が同値である。
固定純冪fiberはA3と双数の積だが、これは全成分の一般横断長さ4とは異なる。
[四次開の被約尽性](fourfold_quartic_nonzero.md) は正確八成分で完了した。次は三次最高項の特殊層と各成分の境界を調べ、全模型の一括素分解を再開条件にはしない。

## 再現

```bash
python scripts/verify_fourfold_quartic_ten_component.py
```

`--write-certificate` は証明書再生成時だけ使用。
既存全Euler/Schouten模型、SymPy、python-flintを使い、外部CASは不要。
全群作用、全Jacobi、全法障害と全Q[s]恒等式を毎回再生成する。
有限体や探索出力を証明の入力にしない。
生成、再検証、組版、保存、形式証明・外部査読を区別する。
