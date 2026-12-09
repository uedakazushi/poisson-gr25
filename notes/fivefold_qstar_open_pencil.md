# 開標本の大域Casimir pencilと葉閉包の正規化

2026-12-10 / v0.50

証明の正本は主原稿の節 sec:fivefold-open-projective-pencil。
対象は [開標本](fivefold_qstar_open.md) の共役形 p_a であり、
Poisson構造を動かす全局所環とは区別する。

## 現在の成果

- Casimir h=(b+e²/2)/c の有限fiber閉包は X_eta=Y5∩V(p23²−2p03p34+2eta p13p34)。
  全有限etaが安定化群により同型。整な次数10のGorenstein四様体、双対化層O(−2H)で、
  一枚の4次元葉の閉包となる。
- 座標超平面H0=ker(e3^∨)の中の等方二平面を集めた三次元quadric cone Σ0に沿って非正規。
  η=0の被約特異点集合はΣ0∪Λ、Λ={e1⊂M⊂e1^{⊥ω}}≅P2。
- S=V(x2²+2x0x4)⊂P(H0)は頂点e1のquadric surface cone。
  根基e2を含まないため、E=ℓ^{⊥ω}/ℓはS上のrank3bundle。
  Z=P_lines(E)→X0のStein有限部分が正規化である。
  Z→X0の唯一の正次元fiberはM0=<e0,e1>上のP1で、正規化への射は小さい。
- ZのK=−3ξ−2h_S、例外P1との交点は1。
  従って正規化はM0の上の点でQ-Gorensteinでない。crepant解消とは扱わない。
- M0のチャートで A=C[a,b,c,d,f]/((ad−bc)²−2d(cf−d²))。
  正規化は B=C[a,b,c,d,v,w]/I2([[b²,w,d],[v,a²+2d,c]])、
  f=(v+w)/2−ab、導手は正確(c,d)。
  Bの被約特異台は(b,d,v,w)、原点のCM typeは2。他の特異点はA1曲面×平滑二次元。
- 無限遠memberはp13=0とp34=0の二成分。どちらも正規な次数5の四様体で、
  各々が4次元葉の閉包となる。特異型は既存の新17特殊memberの二形式の議論に帰着する。

## 再現と証明の区別

[検証器](../scripts/verify_fivefold_qstar_open_pencil.py) と
[証明書](../certificates/fivefold_qstar_open_pencil.json) が、
全EulerからのCasimir・Pfaffian、二無限遠成分の階数4標本、
局所方程式、正規化の行列式表示と消去を再計算する。
整性・正規性・Stein分解・導手の逆包含・非Q-Gorenstein性は本文で証明する。
独立した担当の別SymPy実装でも正規化・Jacobian根基・導手を照合した。

## 残る課題

全射影境界の低次元葉、葉閉包の導手の全大域表示、
この特異なコンパクト化と全Poisson変形枝の関係を残す。
有限葉閉包の正規化を、新17成分の一般葉閉包の小さいcrepant解消と同一視しない。
具体的なPoisson構造・葉閉包についての包括的な新規性調査は未了。
