# q* の二十二変数開の標本：局所次元15と新14二成分

2026-12-10 / v0.59

再開は [研究方針](../00_research_plan.md) から行う。入力は [q* 全模型](fivefold_qstar_local.md) の二十二変数開である。証明の正本は主原稿の `sec:fivefold-qstar-open` と、以下に示す各節。

## 確定した全局所結果

`x8=1`、他の x と全 y が零の点 `p_o=q*−E48+E85−E111` は全137式を満たし、Δopen=7。明示的なSp4行列による全126 Euler共役で `p_a=−E103+E85+E118−E121` へ移る。全Jacobi微分の階数104、接次元22、G/H軌道次元12であり、軌道を除いた法接空間は十次元となる。

**全局所次元は正確15。既知Sp1成分と新しい二つの14次元成分を通り、全局所環と完成環は非被約・非Cohen–Macaulayである。** 通過成分の尽性、nilradicalの具体形、正確な深さ、全準素分解は未決である。

| 結果 | 証明と確認の範囲 | 正本 |
| --- | --- | --- |
| 二次障害錐 | 十法方向の十四式、被約台は七つのA4。全場合分けと標数0のGröbner計算による錐次元4・次数11。これは全局所枝の七成分性ではない | `prop:fivefold-qstar-open-quadratic-cone`、[基礎検証器](../scripts/verify_fivefold_qstar_open.py) |
| 上界15 | 全像消去後の五次jet idealから40初期生成元を得る。唯一の四次元支持の一般長さ1、重複度公式、正則最高枝、同変曲線三本の尽性を用いて16次元成分を排除する | [五次障害と同変曲線](fivefold_qstar_open_local.md)、`thm:fivefold-qstar-open-sharp-upper` |
| 下界15とSp1帰属 | 正確なPoisson二族を構成し、全Euler共役で既知Sp1表示族へ同定する | `prop:fivefold-qstar-open-Sp-one`、[成分検証器](../scripts/verify_fivefold_qstar_open_components.py) |
| 新14二成分 | 全接15・H軌道14・一法方向の非零二次障害から全環C[[14,z]]/(z²)。全安定化Lie内の階数一方向が一つ／零で分離。全Euler収縮で両者はp_oとq*を含む | [新14成分](fivefold_qstar_open_fourteen.md) |

五次必要idealの被約台はA3、A2、三次元quadric、A4の四部分となるが、唯一のA4は実際の最高次元枝として延長しない。二次錐の七平面や五次の四部分を全局所枝の数へ読み替えない。

## 安定化群と葉の幾何

[全G/H安定化群](fivefold_qstar_open_groups.md)はそれぞれGa²⋊Gm、Ga²⋊Gm²で、連結である。全成分を極大トーラスの共役性と全126 Euler作用で調べており、Lie環だけの計算ではない。Casimir基底には全アフィン群が作用する。

共役アフィン開の多項式座標 `A=a+de, B=b+e²/2` では、括弧は `{A,B}=−2B, {A,c}=−2c, {d,e}=1` のみ。全有理中心は C(B/c)。開内の全四次元葉は A3×Gm、階数二台 B=c=0 の二次元葉はA2である。

[Casimir pencilの射影葉閉包](fivefold_qstar_open_pencil.md)も決定した。全有限memberは互いにG同型な非正規次数10四様体で、正規化はquadric cone上のP2束から一つのP1を小収縮して得る。唯一の特殊点は非Q-Gorensteinであり、他の特異点はA1×A2型である。特殊点チャートで正規化の行列式表示と導手(c,d)を求めた。無限遠memberは二つの正規次数5線形切断からなる。射影境界の低次元葉の全層別と導手の全大域スキーム表示は未決である。

## 次の具体的な着手

1. 十法方向の全形式Jacobi環で、既知Sp1・トーラス型C^{0,T}_{15,n}・新14二成分の局所枝と、それ以外の枝、交叉、埋込素、nilradicalを認識する。五次必要idealと正確な同変曲線を入力にする。
2. 新14二成分の通常定数交叉は[全W0](fivefold_qstar_fourteen_constants.md)であり、新18成分と第三14成分を含む認証済み全47成分内でQ000包含43・全W0包含38が正確である。[稠密軌道の全群](fivefold_qstar_fourteen_groups.md) と [非定数共通境界の全交叉](fivefold_qstar_open_local_structure.md) も決定済み。Γ13開軌道では両被約成分は正則14次元、交叉はC[[13,u]]/(u²)、被約和集合はA3型。Γ13はSp1にも含まれ、全Poisson局所次元は15・非被約・非CMである。[全境界群・九法重みとSp1特殊軌道の全環](fivefold_qstar_boundary_groups.md)、[六次必要ideal](fivefold_qstar_boundary_local.md)から、零負重みを保持した全九法模型と全通過成分・nilを決める。正切片Qの全正則15点の同定から、既知トーラス型C^{0,T}_{15,n}もb_*とp_oを通る。新Ga成分と[P1から収縮する新S3成分](fivefold_p1_complete_local.md)も含め、b*の全通過成分は正確六つであり、p_a,p_oには[第三の正則14成分](fivefold_qstar_open_rays.md)も通るので下界七つとなる。P1自体は全環 `C[[14,u,v]]/(uv,v²)` と唯一のS3帰属まで確定し、b*でのS3形式枝と全九法準素構造を次に調べる。

法重みには正負双方があり、全法空間を正に縮約する単一の重みを仮定しない。固定部分だけの分解を全環へ読み替えない。再現コマンドは [五様体の再現手順](../docs/reproduction/fivefold.md)。
