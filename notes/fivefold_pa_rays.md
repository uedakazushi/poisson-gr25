# 開標本 p_a, p_o の七枝の尽性

2026-12-12 / v0.62

[主原稿の証明](../papers/sections/fivefold_pa_rays.tex) の
`thm:fivefold-pa-seven-branches`、`cor:fivefold-pa-all-pairs` を参照する。

## 全被約完成環

**通過大域成分と被約形式枝はどちらも正確七つ**であり、各被約成分の完成全体が対応する一枝になる。
全Poisson環は次元15・接次元22・Hilbert–Samuel重複度14、非被約・非CM。
既知 [b* の六枝](fivefold_s45_boundary.md) に第三14成分が加わる。
大域成分数の下界は変わらない。

十二軌道因子を除いた十法座標 `(V,B,R,C,F,M,U,H,T,Z)` は
`(n0,…,n9)` と接写像が恒等の形式座標変換で結ばれる。
全被約完成環は次の七素の交叉で定まる。各行で省略した座標は全て零。

| 成分 | 使用座標 | 追加の式 | 含む[十曲線](fivefold_qstar_open_rays.md) |
|---|---|---|---|
| Sp1 | B,M,H | | L,H−,H+ |
| Torus | V,C,H,T | VH=2CT, B=−C² | V,Q,H+ |
| Ga | H,T,Z | | H+,S− |
| S3 | U,H,Z | C=U², B=−U⁴ | P1,H+,S− |
| 14 I | U,H | B=−U⁴/4 | P0,H+ |
| 14 II | U,H | B=−3U⁴/16, C=U²/2 | P½,H+ |
| 14 III | U,R | V=2UR, F=−4R, C=U², B=−U⁴ | P1,A |

Torusのみ三次元非退化二次錐、他の六枝は正則。
全二十一組の通常交叉のうち非被約な五組は S3/I、S3/II、I/II の
`C[[H,U]]/(U²)` と I/III、II/III の `C[[U]]/(U²)` である。
全接錐の被約台は上四行の接錐と最終行の接平面の和集合になる。
全非被約完成環の準素分解、接錐のスキーム構造と埋込素の詳細は残る。

## 主要な入力

- p_aの線形切片でn7=1と置くと、像方向と法方向を合わせた113次元の空間がb*の線形切片と一致する。新旧像添字の交換は81,94,116と62,84,104。n7軸の一般点へ移した六枝を整なグラフで延長する。Torusの式は `VH=Cγ(T)`、γ'(0)=2。S3の負冪候補はV,R,F,MのZ定数項に限り、旧正軸の実際の係数で消える。
- [対角P1の負曲線](fivefold_pa_p1_local.md)の点から二重みで作る実二変数曲面が、P1と反対角Aを同じ正則14枝の中で結ぶ。これは単一のshearで極が発生した構成とは異なる。
- 対角Lの非零部分の全環は十三平滑因子を除いて `C[[a,b,c,d]]/(9a²+4d²,ab,bd,acd,ad²,cd²,d³)`。全準素分解も得られ、深さ13、nil三乗零・二乗非零である。負斜線S−では全接錐の重複度11とGa/S3の一般全長の和が一致し、二正則枝、被約node、全CM性を得る。さらに[全準素分解](fivefold_negative_primary.md)により、非零負軸と同じ全完成環、二準素部分の交叉長4とCM型3を得る。
- 各曲線の一般点で各被約成分が正則であることから、[軸の一意性](fivefold_bstar_branches.md)を成分ごとに適用する。横断次元一の場合も、非零指標なら十曲線、零指標ならGa枝内のT軸となり、全て既知の高次元枝に含まれる。

## 再現

```sh
python scripts/verify_fivefold_pa_rays.py --write
python scripts/verify_fivefold_pa_rays.py
```

[検証器](../scripts/verify_fivefold_pa_rays.py) はPython、SymPy、python-flintで
全126方向の二点の消去と有限次数の初期部分、切片の一致、曲面の法射影、
第三14成分の全二変数Jacobi、整形後の全21交叉を再計算する。
[証明書](../certificates/fivefold_pa_rays.json) を生成・通常照合済み。
全イデアルの認識、軸一般点からの延長と尽性は原稿の幾何学的証明を併用する。
形式証明器、外部査読、包括的な先行性確認は未実施。
