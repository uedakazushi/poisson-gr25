# poisson-gr25

2026-12-08 / v0.34

## 最優先目標

**滑らかな次数5 del Pezzo 四・五・六様体の全正則Poisson構造をそれぞれ決定する。** 全構造の尽性、正確な既約成分と一般元、境界、自己同型による同型条件を目標とする。成分数の下界や固定部分の分類は中間成果であり、完全分類は未完成である。最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、[内在的分類の入口](notes/intrinsic_classification.md) へ進む。

## 四・五・六次元の内在的分類

Euler同型による全bivector空間に、制限後のJacobi条件を直接課す。全Poisson延長可能性を分類の前提にしない。四・五・六様体では射影Borel固定点はそれぞれ二点であり、全既約成分は少なくとも一つを通る。四様体では全成分がq_B一点を通ることまで強め、全31変数模型の幾何的極小素分解へ還元した。五・六様体では、捕捉された全局所枝を決め、大域閉包の重複を同定することが尽性への経路となる。

| 対象 | 全変数 | 今回までに認証した成分と全捕捉 | 再開先 |
| --- | ---: | --- | --- |
| 四様体 Y4 | 56 | **全被約成分は正確33個（16,11,10,9×3,8×14,7×13）**。一般rank2は4、rank4は29。C3_9の一般重複度10・商A1×Gm。C10との指定交点は全接14・局所次元10、正規形の開上の被約交叉は八次元軌道 | [全33成分](notes/fourfold_full_classification.md)・[交叉点](notes/fourfold_cubic_nine_intersection.md)・[一般局所環](notes/fourfold_cubic_nine_local.md) |
| 五様体 Y5 | 126 | **少なくとも二十全成分（21,17×2,16×5,15×12）**。既知rank4十九成分は全てQ000を通る。Q000全局所次元17〜24、K外十九線形チャート、零基底の全正fiberを127式で明示。L/Vの被約定数交叉は次数6の非正規Ξ8。k=0/1の全被約十/七形式枝と六/七大域成分、新M16/L15/V15の指定開の同型・全群・中心・葉を決定。全尽性と全相対厚みは未決 | [全正fiber](notes/fivefold_positive_model.md)・[十九チャート](notes/fivefold_linear_cover.md)・[局所上界24](notes/fivefold_compatibility_bound.md)・[共通定数退化](notes/fivefold_constant_core.md) |
| 六様体 Gr(2,5) | 252 | 認証済み33成分。純被約尽性と混合全捕捉。q30の全五次初期idealを決定、局所次元26/27は未決 | [六様体の全捕捉](notes/mixed_fixed_atlas.md)・[全五次局所計算](notes/sixfold_q30_completion.md) |

四様体のrank≤2被約台はGaussian16、C11、D7、B7、C7,Lie、C7,affの正確六成分で、後四つは七次元である。D7は既知二つのrank4成分内、B7はトーラス固定由来の四rank4成分内の境界なので、全Poisson空間で一般rank2の成分は正確に16・11・7・7の四つとなる。新しいC7,Lieはqρ=e∧(h+ρz)の飽和閉包で、一般同型はρ一致、一般安定化単位成分Ga×Gm。C7,affは(e−∂d)∧(h+z)の軌道閉包で、稠密G軌道・一般安定化Gaを持つ。両成分は全56方向の接7と実族次元7の一致で認証し、一般に被約・滑らかである。

このrank≤2の尽性は非Gaussian構造の次数≤2還元、G3最高項の排除、G7・L3・T3の全低次補正、最高二次部零の全層分類を組み合わせて得る。G7の非例外fiberはGaussian A5、例外はA4×Spec C[s,K,J,H]/(sK,sJ,sH)。L3/T3のfiberはA4、ρ=1だけA5。ρ=−3/5の追加補正はC7,Lieに退化で入り、ρ=1の非零補正はC7,affを与える。固定最高項fiberの被約性と、全rank≤2スキームの厚みは区別する。階数2の特殊軌道・全境界の非被約構造は別に残る。

一般rank4では [10次元成分](notes/fourfold_quartic_ten_component.md) を六次元線形Poisson空間のG飽和として構成した。一般正規形は λq_s、q_s=Θ1+Θ0+Θ11+sΘ7 で、s≠1。一般同型はsの一致とλ~−λで決まり、G安定化群は自明。Pf(q_s)=(1−s)(ac−b²)^3 で、s=1はGaussian境界となる。一般全接12、一般横断Hilbert関数(1,2,1)・長さ4を全56方向から認証した。さらに [純二次分類と低次補正](notes/fourfold_quadratic_classification.md) から、一般に被約・滑らかな8次元全成分を三つ得た。これらの一般G軌道は7次元である。

全21方向の純二次Poissonスキームの被約台は、次元7・4が四つ・3の正確六成分に分類した。半単純非零に加えて [冪零](notes/fourfold_nilpotent_corrections.md)・[零共変量](notes/fourfold_zero_covariant_corrections.md) の最高項についても、全一次16・定数6方向の補正fiberを決定した。冪零型では通常A4、共鳴点のA5、Gaussian A8に加え、二つのA5がA4で交わるfiberが現れる。この解析から新しい滑らかな7次元・rank4全成分を四つ得て、一般最高共変量が非零冪零である全成分はこの四つで尽くした。零共変量のGaussian型には非被約fiberもある。Θ7の三rank4枝のうち、R2の稠密軌道を通る全成分は既知の三つと決定し、R3から新しい8次元全成分Z8を認証した。[R1全族](notes/fourfold_R1_membership.md) は全パラメータの実変形によって新しい三次九次元全成分C3_9に含まれる。固定最高項fiberの分類に、各枝の全成分への包含を組み合わせる。

[次数一以下の層](notes/fourfold_affine_components.md) にある二つの7次元・rank4全成分では、各代表の全完成局所環が `C[[t1,…,t7,x,y]]/(x²,xy,y²)`、一般重複度3である。各成分は稠密G軌道を持ち、一般安定化群は `Ga×μ2`。さらに [全アフィンrank4分類](notes/fourfold_affine_classification.md) により、次数一以下という閉部分内のrank4被約台は正確23成分、次元は8が二つ、7が二十一個と決定した。modularベクトル場の三単根・二重根・三重根・零の四型から、それぞれ6・12・4・1成分を得る。この23を全56変数の成分数へ加算しない。[全23部分の帰属](notes/fourfold_affine_membership.md) と [三重根四族](notes/fourfold_affine_cube_membership.md) は全て決定した。追加の一次全成分A7,mod2とA7,vertはいずれも七次元で、一般重複度は3と11。後者の全法環はHilbert関数(1,4,5,1)を持つ。[全安定化群](notes/fourfold_affine_stabilizers.md) はそれぞれGa²、Ga×μ3。前者の非零スカラー倍は倍率の一致で同型類が決まり、後者は全て同型となる。前者の固定最高一次部上では、相異なる同型類が同じPfaffianを持つ。

[四次最高項の全開部分](notes/fourfold_quartic_classification.md) は `Gm × A4 × X21`、X21は21変数・98全式であり、最上位14式を二つのtransvectant恒等式へ移す。[全四次開の被約尽性](notes/fourfold_quartic_nonzero.md) により、正確8成分（Gaussian16、C10、D_CとE9の9次元二つ、C4・D_A・D_Bの8次元三つ、Q7）で尽くされる。二元五次残余Pの単純根と多重根を分け、単純根が六次残余Aの根にならない補題、飽和ideal、残る六つの全fiberを使って全点を覆う。最高次数四の一般rank4全成分は正確七つであり、残る次数三以下も下記の全補正・帰属を用いて尽くされる。

[純三次部分](notes/fourfold_cubic_classification.md) は正確三成分、次元6・5・4である。`q=Θ2−Θ6+Θ12−Θ28` と `β=Θ1+q` から新9次元全成分 `E9=closure((G×Gm)β)` を得た。全56接9と実族9が一致し、一般に滑らか。一般安定化群はμ3、一般同型はλ~−λとなる。B4の稠密最高項の全低次fiberはA4、B5の幾何的一般最高項ではA4×双数環である。純三次三成分を全成分数へ別途加算しない。

[零共変量の全局所環](notes/fourfold_zero_branch_membership.md) から得たZ8は稠密G軌道を持ち、一般安定化群μ3、一般重複度5である。代表での全完成環は `C[[t1,…,t8,u,v]]/(uv,u³,v³)`、法Hilbert関数は(1,2,2)。R2の代表では全完成環の被約法部分が通常三重点となり、通過する全成分はC4、C^(2)_(8,0)、C^(2)_(8,2)の正確三つである。法nilradicalは平方零・長さ2。いずれも全56方向の有限消去から得る全局所環であり、有限jetのみの結論ではない。

**四様体の全被約尽性は完了した。** [全33成分](notes/fourfold_full_classification.md) の証明は最高次数4・3・2・1以下の全点被覆による。三次最高項からはC3_9、C3_8,a、C3_8,b、C3_7,G、C3_7,ngの五全成分を得る。二つの八次元成分と非Gaussian七次元成分は一般に滑らかであり、Gaussian最高項の七次元成分は全完成環 `C[[7,x]]/(x²)`・一般重複度2を持つ。C3_9では実H軌道八方向と商パラメータを保持した全相対消去から、三法変数の一般局所環・Hilbert(1,3,3,3)・一般重複度10、Cohen–Macaulay性と型3を決定した。一般商はA1_r×Gm_λ、全安定化群はGaである。商の正規形はsJ≠0全体に適用できるが、一般局所環の適用範囲は別の非空開部分であり、r=0のC10との交叉へは流用しない。[r=0の交叉点](notes/fourfold_cubic_nine_intersection.md) は全接14・局所次元10であり、正規形の開sJ≠0上のC10との被約交叉は一つの滑らかな八次元H軌道と決定した。七次までの全六法Hilbert関数は(1,6,17,32,45,63,71,75)。有限初期台の二平面を全形式枝とは同一視せず、交叉の厚み・他の通過成分と除外境界を残す。既存の [全22変数模型](notes/fourfold_rank_four_local.md) は厚みと交叉の解析に保持する。Y5・Y6の全成分尽性は引き続き未解決である。

五様体の一般的な定数構造は三パラメータQ(α,β,γ)で表せ、同型条件はαとβの交換だけである。全接空間はα=β=1で39、それ以外で38。[既知十九成分の共通定数退化](notes/fivefold_constant_core.md) により、一般rank4の既知十九全成分は全てQ000を通る。そのうちL/Vを除く十七成分は定数A10全体と十三次元のG飽和閉包を含み、L/VもQ(0,0,γ)の全直線と十一次元の飽和閉包を含む。Gaussian21成分は一般rank2で、Q000を含まない。未知の成分が同点を通ることは未証明である。

[L/Vの定数交叉](notes/fivefold_constant_intersection.md) は両者とも正確に同じ既約八次元のΞ8であり、全定数A10を含まない。二元二次式Uと三次式Tの可除性の閉包を四つの三次小行列式で定義する。[行列式構造と正規化](notes/fivefold_constant_determinantal.md) により、次数6・Cohen–Macaulay・非正規、被約特異集合A7、全正規化を3×3階数一行列錐×A3と同定し、全導手(U)を決定した。正規化環を元の環で割った加群は、Tの四係数の多項式環上で階数2、生成次数1の自由加群となる。U=0かつTが三単根を持つ点の完成環は七つの平滑変数と三座標軸の積である。これは被約定数交叉の三枝・重複度3であり、全Poisson環の枝数・重複度ではない。全28法相対模型のL/V由来の被約部分はα=β=0に支持される。

[x4軸の実Poisson点](notes/fivefold_x4_point.md) p=Q000+E32+E67では、全接29、G/H軌道11/12、安定化単位成分Ga4、全H法17である。14二次式と真正な追加35三次初期式から全局所次元≤20を証明した。七閉集合は二次障害の被覆であり、全形式枝や全成分とは数えない。この上界はpに限り、Q000自身の上界24を変更しない。

[大域syzygyと適合式](notes/fivefold_global_syzygies.md) では、Mの全syzygy加群が303本の一次係数syzygyと選択した103本の二次係数syzygyでQ上生成されることを証明した。共通の3二次・1三次・303四次・103五次式が、K外の全十九チャートで重み三模型をスキームとして記述する。303四次式は低次数idealを法として線形独立である。103の最小性、四次式だけの十分性、K上のscheme同値は主張しない。重み四・五の全正fiber条件は別に保持する。

Q000では、全28法模型の零重み三変数を固定した [全25正法fiber](notes/fivefold_positive_model.md) のJacobi idealを、重み2/3/4/5の3/49/64/11本、計127本で明示構成した。有限jetではない。[十九線形チャート](notes/fivefold_linear_cover.md) の恒等式BℓM=ℓ²Iにより、Kの外でyを消去し、各全fiberをxだけの次数高々9の式へ移せる。[全適合条件の次元評価](notes/fivefold_compatibility_bound.md) は必要閉集合dim≤11を与え、零重みと軌道を戻した全局所次元は **17≤dim_Q000≤24** となる。証明は十一変数線形切断上の有理syzygyと、標数零の非零性を保証するMacaulay小行列式を用いる。既存の [通常二次](notes/fivefold_quadratic_obstructions.md)、[重み三](notes/fivefold_cubic_obstructions.md)、[正規整CI18](notes/fivefold_rank_three.md) はこの解析の基礎として保持する。

[K上の全六変数閉制限](notes/fivefold_radical_direction.md) は C[r,s,c,h,v1,v2]/(h(h+rs),(r,s,c,h)(v1,v2),(v1,v2)^2) であり、二つの被約A3族から17・16次元の全成分を得る。さらに共通点q*=P17(−1/2,0,1)の [全完成環](notes/fivefold_kernel_boundary.md) は C[[u1,…,u15,X,Y,Z,T]]/(XY,XZ,XT,YZ,ZT) と決まる。三枝は滑らかな17/16/16次元、各二枝の交叉は滑らかな十五次元軌道である。二つの16枝の一般H軌道はともに16次元だが、Euler四ベクトルの縮約階数が32/28なので相異なる全成分となる。この三成分の一般重複度は1、一般G/H軌道は15/16。二つの16成分の全有限安定化群は未決である。

K由来17成分の [全同型条件](notes/fivefold_kernel_moduli.md) は、crs≠0全体でH同型が J=(8c−r)(8c−s)/(rs) の一致、G同型が (J,c⁴) の一致であり、全G/H安定化群はμ3/S3である。J=3とJ=−1も含む。根基射影の基底Poisson構造から順序付き二平面を復元し、残る二元三次式の三根の置換まで含めて尽くした。この三成分の一般構造は、線形切断Fと三次切断Gによる [全有理中心 C(G/F³)](notes/fivefold_kernel_casimirs.md) を持つ。表示チャートのF≠0における一般ファイバーは一枚の滑らかな四次元葉であり、特殊ファイバー・極因子上の全葉と葉の有理性は未決である。

[加法群固定族](notes/fivefold_affine_nonintegrable.md) からは、別の17次元全成分 C17,Ga を得た。一般G/H軌道14/15・一般全接21を持ち、[相対全四法環](notes/fivefold_affine_thickness.md) から一般重複度は正確15、Hilbert関数は(1,4,7,3)、極大idealの四乗は零と決定した。指定点の全完成環はC[[17]]とこのArtin環の積、唯一成分、Cohen–Macaulay・型4である。双有理座標では π=∂a∧∂c+∂D∧(−∂b+tM∂M) となり、t≠0で全有理中心はC、一般葉はZariski稠密である。[全同型条件](notes/fivefold_affine_moduli.md) は p q t(q−p)≠0 上で、Hについて D=(q−p)/t, Z=(p+q)²/t² の一致、Gについて D, A=t(p+q), B=t⁴ の一致である。全G安定化はGa、全H安定化は通常Gaで、p+q=0では反転のμ2が加わる。t=0では全パラメータで中心C(f0)、標準チャートの各ファイバーはA4の葉になる。

[rho由来の一族](notes/fivefold_cubic_thickness.md) は一般重複度3の15次元成分を与える。[全接層と全同型](notes/fivefold_rho_strata.md) では、全lambda≠0の同型条件を lambda′=lambda または1/(4lambda)と決定した。完全不変量 k=(2lambda+1)²/(8lambda) の例外値は正確0,1,−1/8,9/8,4/3で、それ以外の全完成環はC[[14,z,t]]/(t³)。k=4/3と9/8の全完成環は、それぞれC[[14,z,t,v]]/(zv,tv,t³)、C[[14,z,t,v]]/(zv,t²v,t³)である。各交点を通る全成分は正確二つであり、一般重複度1と2の別々の15次元成分を認証した。新二成分は稠密G軌道を持つ。二primary成分の交叉は滑らかな14次元軌道、またはその二重構造となる。

[十五次元四成分の全中心と葉](notes/fivefold_rho_leaves.md) のうち、最初の三成分は標準チャートの多項式座標で三次元線形Poisson構造と二次元定数symplectic構造の積として記述する。全有理中心はC(h)、非零ファイバーは一枚の四次元葉でGm×A3を稠密開に持つ。零ファイバーもチャート内では完全に分類し、lambda=−1/2での分裂を記述した。三成分の一般葉の閉包は有理であり、Poisson関数体には有理Darboux座標を与える。これは大域自己同型による同型や成分の一致を意味しない。負の共鳴lambda=−1からは、稠密G軌道を持つ別の滑らかな15次元成分C15^(rho,−)も得た。H安定化Lie直線の正規化特性多項式で既存の滑らかな15成分と分離する。この第四成分も全有理中心C(h)を持ち、F L≠0という指定開部分の全ファイバーは有理な四次元葉となる。

[負共鳴の平方零三重成分](notes/fivefold_negative_point.md) は p0=q_(-1)+E106+E90/32 の稠密G軌道閉包であり、全完成環 C[[15,x,y]]/(x²,xy,y²)、一般重複度3、Cohen–Macaulay型2を持つ。p0の全中心はC(h0)、標準チャートの全葉も決定した。既存四成分と合わせ、十五次元五成分の一般葉閉包はすべて有理である。標準チャート上ではp0とq_(-1)は多項式Poisson同型だが、全接17/18・G軌道15/14が異なるため大域的には同型でない。

[負共鳴点の全完成環](notes/fivefold_negative_crossing.md) は C[[14,z,t,v,w]]/(zv,zw,tv,v²w,t²w,t³)。q_(-1)とq_(-1/4)を通る全成分は正確三つ、一般重複度3/1/3で、三組のprimary交叉は十四次元軌道上の長さ1/2/2の厚みとなる。全環はCohen–Macaulay型3・閉点重複度7。[四稠密軌道の全安定化群](notes/fivefold_rho_stabilizers.md) はp3,p4,p_minus,p0の順でG側μ3/μ4/1/1、H側Gm/(Gm×μ2)/Gm/Gm。全非零スカラー倍はG同型である。

[k=0共鳴点の全有限模型](notes/fivefold_rho_zero.md) は q_(-1/2) の全完成環を十三軌道因子と23変数・72個の次数二以下の式へ帰着する。全七法方向は一つのGトーラスに固定され、全通過成分の一般G安定化群はGmを含む。[五次Macaulay計算](notes/fivefold_rho_zero_completion.md) は残余の多項式倍を含め、真正初期式 x2²x5³ を与える。必要初期台の最大次元は2となり、実二パラメータ族と13軌道による下界と合わせ、全局所次元は正確15である。必要初期台の六平面は全局所枝とは数えない。全被約十枝と六大域成分への対応は下記で決定し、全primary構造と交叉の厚みは未決。

[零共鳴からの二トーラス三成分](notes/fivefold_rho_zero_torus.md) は、実曲線 Q(f)=q_(-1/2)+f eta+f²(8n6−256E26) の非零点から得る。共役代表pの全完成環は C[[14,z0,z1,z2,z3]]/(zi zj:i<j)、被約Cohen–Macaulay型3・Hilbert–Samuel重複度4。全正規化群による四軸の大域クラスは {0},{2},{1,3} なので、相異なる15次元全成分は三つである。一般G/H軌道13/14、全G安定化T²、全H安定化は前二成分がT²⋊μ2、第三がT²。第三成分のpでの完成環は C[[14,r,s]]/(rs) で非正規となる。これら三成分の一般重複度は1。q_(-1/2) を通る全大域成分は、Cρ15とこれら三成分・下記のSp型二成分の正確六つであり、全被約局所枝の尽性によって他の通過成分も排除した。

[二トーラス三成分の中心と葉](notes/fivefold_torus_geometry.md) は全t≠0でlog-canonicalなGm⁵開を与える。t∈Qでは全中心C(h)・各トーラス葉Gm⁴・一般葉閉包有理、t∉Qでは中心C・葉Zariski稠密。従ってvery generalな非可積分性とZariski稠密な可積分層が共存し、非空Zariski開で一様な非可積分性とはしない。全t≠0で{f,g}=1となる有理関数対がなく、既存rho積型と双有理Poisson非同型。[全同型と接層](notes/fivefold_torus_moduli.md) は四軸全tのG/H13/14、全安定化、一般G商の有理曲面・H商の有理曲線と全接跳躍点を決定する。節点軌道の正規化上は連結二重étale被覆H/T²→H/(T²⋊μ2)となる。表示族外の全特殊構造・射影境界の葉は未決。

[零共鳴点の全被約枝](notes/fivefold_zero_exhaustion.md) は q_-1/2 の被約完成局所環を正確十枝（七正則・三pinch point型）へ分解する。全枝は十五次元で、全Euler族の共役により C^rho_15、T型三成分、Sp型二成分の正確六大域成分へ対応する。形式枝数は1,1,1,2,3,2、全Hilbert–Samuel重複度15・被約化の重複度13。全primary構造、埋込素、交叉の厚みは未決。Sp二成分の [全表示族の中心と葉](notes/fivefold_sp_geometry.md) は全非零パラメータでlog-canonicalなGm⁵開を与え、有理値で中心C(h)・Gm⁴葉、非有理値で中心C・Zariski稠密な葉となる。共通零点も中心C(ac/b²)・指定開の各fiberがGm²×A²葉と決定した。表示族の補集合・射影境界の葉と、五様体全体の成分の尽性は残る。

[k=1根基点の全十六法](notes/fivefold_rho_one.md) は二次障害41式・Gröbner基底225本から、全局所次元17・Hilbert–Samuel重複度1を与える。唯一の17次元通過成分はC17^Kである。零法3と零像12による滑らかな零基底上で、正像80を重み1〜6で厳密に消す有限再帰を定義し、全相対残余を正重み12以下へ有限化した。下記の全正13法fiberの分解で全被約枝を決定した一方、零基底への全依存を戻した相対idealの全primary構造・交叉の厚みは未決である。

[k=1の非零零基底と正13法](notes/fivefold_one_branches.md) は、Q(u)=q_(1/2)+u(E100−E69)+2u²E70の全非零点で全完成環C[[14,z,t]]/(t³)、唯一通過成分C^rho_15を決定する。SL2同変な零基底はadjoint三変数であり、非零半単純・非零冪零部分の全局所環を用いて、rhoの零切断形式枝以外の全被約形式枝を零基底原点へ支持させる。正13法fiberの全像補正・全Jacobiを展開し、全715係数を独立125式へ圧縮した。通常次数≤9、正重み≤10で、有限jetではなく全fiberのidealである。全125式の被約分解は次項で決定した。全零基底依存を持つ相対idealの全primary構造と交叉の厚みは未決であり、閉fiberの非被約構造を全相対環の厚みへ流用しない。

[k=1の全被約七枝と三成分](notes/fivefold_one_positive.md) は、全125式の正13法fiberを正確六枝T・B0・B1・M・L・Vへ分解し、零切断と12軌道因子を戻して正確七形式枝・七大域通過成分（17,16×3,15×3）を得る。新M16/L15/V15は一般rank4・一般重複度1・G/H14/15で、L/Vは稠密H軌道を持つ。[Mの全同型](notes/fivefold_one_moduli.md) はδ=h²+ei/2≠0を正規形αN(1/4,8z)、α²=16δ、z=(j−16ei)/(128δ)へ移し、H同型をz′=zまたはzz′=1、G同型をこれにα′²=α²を加えた条件で尽くす。一般G/H商の関数体はC(α²,z+z⁻¹)/C(z+z⁻¹)。全G安定化はz≠±1でGm、z=±1でGm×μ2、全H群も例外の積法則を含め決定した。[L/Vの全群](notes/fivefold_one_stabilizers.md) はGでGm×μ2/Ga、Hで(Gm⋊μ2)×μ2/Ga⋊μ2となり、非零倍のG同型は両者とも倍率の二乗一致である。[Mの全中心](notes/fivefold_one_m_leaves.md) と [L/Vの中心・葉](notes/fivefold_one_leaves.md) により、三成分の一般構造は全中心C(h)と有理な一般葉閉包を持つ。M正規形の全(s,k)とL/Vの稠密H軌道で、指定開の全fiberも一枚の非空有理葉と決定した。Lは対数積A1×Gm4で有理Darboux対がなく、Vには存在するため双有理Poisson非同型。Mのs≠0では正確二次の対数部分体を得るが、全体のDarboux不存在へは流用しない。Mのδ=0、L/Vの軌道境界、射影境界の葉、両共鳴の全相対厚みと五様体全体の尽性は残る。包括的新規性確認・形式証明器による検証は未了。

次の第一課題は、五様体全体の成分の尽性である。[Q000の全正重み模型](notes/fivefold_positive_model.md)、[十九線形チャート](notes/fivefold_linear_cover.md)、[L/Vの定数交叉と全正fiber標本](notes/fivefold_constant_intersection.md) を再開先とする。L/Vの実際の零基底曲線はx4=0だがx19≠0に入り、全127式を満たす正法座標まで確定した。まずℓ=x19の開でこの二標本の周囲を分解し、既知成分への帰属を追う。x4開の一括分解は未完であり、任意に選んだチャートから、帰属の分かる標本を持つチャートを優先する方針に改める。全25正法方向・重み2/3/4/5の127式は保持し、他チャートとの重なりとK上を確認した後、零重み三方向の依存を戻す。Q000全局所次元は17以上24以下、既知rank4十九成分は全て同点を通るが、未知成分の捕捉と全成分数二十の尽性は未証明である。定数三パラメータはH同型でも消せず、L/V由来の部分はα=β=0に支持される。跳躍直線α=β=1、非半単純・零水平層、k=0/1の全相対primary構造・交叉の厚み、Mのδ=0、各表示族の補集合と射影境界も保持する。

四様体の全T固定スキームは共通A1で交わる5 A2の被約和で、一般安定化群の単位成分TとWeyl作用から四つの全8次元成分へ分かれる。rank4 Borel点では、全接24方向の二次障害から全局所次元≤18を得た。これは全高次枝の分類ではない。四つの8次元成分の一般同型条件はW(A1)作用で決まり、一般商は2次元。五様体の8 A4は固定部分の成分であり、全Poisson空間ではWeyl作用と全接16により二つの16次元成分を与え、一般同型条件はW(C2)作用、一般商は4次元となる。四・五様体の各Gaussian成分は全接次元16/21と族次元の一致で認証する。

標準平面からの双有理射影 Y4 ⇢ P4 が正則Poisson構造に極を作る明示例も得た。従ってP4の正則Poisson分類をそのまま移すことはできず、当面は上記の全局所問題を優先する（[具体式と検証](notes/intrinsic_classification.md)）。本文に証明と厳密計算を与えるが、具体結果の先行性の包括的確認、形式証明、外部査読は未了。

## 線形切断への制限と延長

滑らかな余次元c≤4の線形切断Yについて、**全双ベクトルの線形延長**を証明した。制限の核は15c+5 binom(c,2)次元であり、Euler写像による自然な線形分裂がある。

| dim Y | 全bivectorの次元 | 制限核の次元 | 全Poisson延長の状態 |
| ---: | ---: | ---: | --- |
| 5 | 126 | 15 | 全延長可能性は未決。零fiberは被約Veronese錐。Cartan三パラメータ族の全非零fiberを九例外点込みで分類 |
| 4 | 56 | 35 | 全延長可能性は未決。零fiberは被約化して次元6/4の二成分。全nilradicalの四乗は零、四次元成分の一般重複度4 |
| 3（V5） | 21 | 60 | 全幾何点が延長。被約和にも原点近傍のSL2同変sectionは存在しない |
| 2 | 6 | 90 | 全PoissonスキームA6に線形section |

四・五様体では全延長を核15/35変数の二次方程式で記述し、任意の非空fiberの次元はそれぞれ6/5以下となる。五様体のCartan族では一般fiberが長さ3の非被約一点、九つの例外射影パラメータでは長さ4/5の一点や、頂点だけに冪零構造を持つ直線・二次曲面錐となる。別の非零構造では、fiberはアフィン直線と非被約二次曲面錐の非連結和である。制限写像は五様体の零fiberの全点で非平坦、全余次元c=1〜4で零bivectorにおいて形式的非滑らかである。

V5の自然なPoissonスキームは原点で非被約で、二次冪零元は正確に7次元である。被約二成分の交叉は長さ4であり、EulerとLie作用によるsectionはそこで一致しない。全七パラメータの同変線形分裂を調べ、被約和にもSL2同変な局所正則sectionがないことを証明した。任意の非同変sectionやArtin基底上の任意の族の持上げは未決である。特定のEuler延長の失敗を延長不能と混同せず、今回のfiberの二成分をambientの33成分に加算しない。具体的な新結果の先行性は未確認である。

これらは内在的分類を支える道具として保持する。[制限・延長の入口](notes/linear_sections.md)、[余次元2の零fiber](notes/linear_section_codim2_zero.md)、[非零fiber](notes/linear_section_nonzero_fiber.md)、[V5の族と同変障害](notes/linear_section_v5_families.md)、[一次文献](notes/linear_section_literature.md) を参照。一般の延長可能性とfiberの境界解析は、内在的分類に必要な箇所を優先する。

## 六様体の現在の到達点

**全Poisson構造の完全分類は未完成。33個の相異なる既約成分を明示し、純二表現内の被約なPoissonスキームの既約成分をすべて決定した。未知の全成分の尽性は混合問題だけに残る。半中央方向では全正9変数の被約五枝へ進み、最大枝を標準成分へ同定した。別の枝から、一般安定化群Ga³・一般階数6の新しい26次元成分を構成し、全4法方向の有理積分により指定点の滑らかさと唯一成分を証明した。さらに二つの特異点から三次族と有理族を構成し、同じ行列型(2,3)を持つ二つの異なるGa³成分を認証した。第七中央方向の全二次錐八枝、可換冪零二族の一般軌道分類も得た。第一・第二境界点の全完成局所環は共に正則26次元上の二重構造で、それぞれ唯一の成分を持つ。r1/r2は全完成環C[[25,u,d,z]]/(uz,zd²)、標準27次元と二重26次元成分の交わりまで決定。五枝の残る特殊部分とq30の全局所問題を次に扱う。**

純部分は
\[
(\operatorname{Pois}(X)\cap W_+)_{\mathrm{red}}=C_+,
\qquad
(\operatorname{Pois}(X)\cap W_-)_{\mathrm{red}}=C_-\cup D_{20}
\]
である。純＋の階数4以上は滑らか、純−の階数4以上は被約である。純＋の特異点集合は階数2の11次元族。D20は既知の混合成分に真に含まれるので、全成分数に加算しない。純部分全体の冪零構造や全特殊軌道の同型分類は未決である。

25次元・一般階数4の成分のうち、一つは五パラメータ有理族からの C_25,4^nl（一般安定化群の単位成分Ga²）、もう一方は次数6の一パラメータ多項式族からの C_25,fin（一般安定化群有限）である。C_25,finの射影化はPGL5の稠密開軌道を持ち、一般の射影Poisson構造は一つの同型型になる。純尽性とこれらの有理族について、証明・検証コード・証明書を現行原稿と併せて保持する。

さらに23次元・一般階数4の成分 C_23,nr を得た。全Poissonスキームはその一般点で非被約であり、横断局所環はHilbert関数(1,5,2)、長さ8のArtin環である。被約な成分の一般点はG×G_mの一つの軌道をなし、一般G軌道は22次元、その射影化には稠密開G軌道がある。これは13変数への制限だけでなく、全252方向のJacobi変形から得た結論である。

一般階数6の二成分 **C_27,6、C_25,6** を構成した。C_27,6は4パラメータ有理族とG×G_m作用から得られ、全接空間27・族と軌道の微分階数27によって滑らかな点と成分性を証明する。族全体をE15の一径数冪単群が固定するため、一般安定化群の単位成分はGa、一般G軌道23、アフィン商4次元・射影商3次元と決定した。C_25,6は3パラメータ有理族と四次障害により得られ、一般安定化群の単位成分はGa²、商次元は3/2である。さらに三パラメータを保持した三次jetを構成し、基点q6の全完成局所環を **C[[u1,…,u25,d]]/(d⁴)** と決定した。q6を通る成分は唯一で被約台は滑らか、全PoissonスキームのC_25,6に沿う一般重複度は4、一般全接空間は26次元である。両成分ともG軌道22の点を持ち、既知の同次元成分から区別できる。高次数13変数閉部分の二つのA³枝はそれぞれC_25,6、C_27,6に含まれ、四枝全ての包含先が決まった。各枝の全境界での包含先の唯一性までは主張しない。

完全分類に向けた入口は [四つの実際の線形Poisson族](notes/mixed_fixed_atlas.md) である。全240変数スライスの非負縮約により、任意の混合成分がA1、A3、A2、A3の指定開部分の少なくとも一つと実際に交わる。群作用で代表を選ぶと、**五つの実際のA1族と八点**になる。二次元固定族では全G/H軌道が比率τ∈P1で分離され、他の二つのA3族はそれぞれ二A1族と三点で覆われる。五族の全接空間層も決定し、5s²−9s+1=0による例外を含む。接空間が一定でも高次局所枝が一定とは証明していない。

この代表被覆から、次の追加捕捉を得た。

| 適用対象 | 法表現からの還元 | 実際の縮約と残る部分 |
| --- | --- | --- |
| 二次元固定族L2の14次元飽和を含む成分 | 70相対法変数から12固定方向 | 全238座標の非負作用で三つの実際のA7へ。比率込みの飽和はN24、A3、A2 |
| P_Jの16次元飽和を含む成分 | 全56変数の多項式ideal、通常次数≤18。固定法部分P1⊔P1⊔P4 | 両端はA3/N24内の実点へ。中央の全法錐・ideal分解は未決 |
| 孤立代表qJ（q+B2と共役）を通る成分 | 84法変数から二点＋四P1 | 二つの実際のA7、または法錐の中央P1。二A7の飽和はN24、N13 |

四つの相異なる21次元冪零族A2、A3、N24、N13の一般Poisson階数は4、6、4、4、一般G/H軌道次元は18、18、17、17である。**これらは全Poissonスキームの既約成分と認証したものではなく、33成分の下界に加算しない。** 各族の一般・特殊部分を通る全局所枝、P_J/qJの二つの中央P1、未解析代表、特殊パラメータだけを通る成分が残る。一般族を含む成分の相対計算を、特定値だけで族と交わる成分へ適用しない。

中央方向には具体的な障害がある。qJの中央二法変数だけの完全閉切断はideal x(x−2y)(x,y)^2を持つが、J=E12+E23、D=diag(2,0,0,−1,−1)としてrho(J+tD)∧rho((J+tD)^2)は第一法方向[-2:1]を実際に積分する。他の法変数の二次項が障害を消すため、閉切断の根基から全法錐の方向を二点に限定できない。詳しくは [孤立代表ノート](notes/mixed_isolated_point.md) を参照。

P_Jの一般族に沿う全相対形式問題は、全56法変数を保った多項式idealへ帰着できる。正重みの全236相対方向から像180方向を三角消去し、補正次数は11以下、idealの生成次数は18以下となる。分岐弧も含む全方向の模型だが、生成式の全展開・最小素分解と特殊uだけの成分は未決である（[全相対有限模型](notes/mixed_pj_relative.md)）。

P_Jの中央固定二次元pencilでは、一般uにおける**通常の非零一次相対法方向からの三次jet可能方向が正確に[1:0]、[2:1]、[7:1]**となる。2χの全8核方向、他指標の二次法成分、一次のu・軌道変化を許す結果である。ただし法項が初めてt^m（m>1）に現れる弧は含まない。模型X³+YZ=0では通常のX方向の三次jetは不可能でも、(X,Y,Z)=(t²,t³,−t³)は実際の弧となる。したがって中央P1全体を三点へ置き換えた成分捕捉はまだ証明していない。詳細は [PJ中央の通常三次jet](notes/mixed_pj_cubic.md) にまとめた。

[2:1]、[7:1]についてはQ[u,t]上の多項式Poisson族P_ν(u,t)、ν=1/2,1/7を構成した。各飽和V_ν=closure(H·P_ν(2,1))は17次元軌道閉包で、その開軌道の不変量は次の通りである。

| 族の添字ν | 第一法方向 | 全接空間次元 | G/H軌道次元 | Poisson階数 | G安定化Lie代数 |
| --- | --- | ---: | ---: | ---: | --- |
| 1/2 | [2:1] | 41 | 17 | 4 | 7次元、非可解 |
| 1/7 | [7:1] | 44 | 17 | 4 | 7次元、冪零度3 |

**両開軌道は四つの21次元冪零族すべての外にある。** 一方、t=0のP_J族はA3に含まれるので、閉包全体の非交叉を主張するものではない。各標本p_νでは安定化代数の中心の外積η_νによるp_ν+sη_νもPoissonであり、G軌道と合わせた微分階数は18となる。s≠0の全点は一つのH軌道に属し、その18次元閉包E_νはV_νを真に含む。E_νの一般G/H軌道は17/18、一般全接空間は41／44である。V_νとE_νはいずれも全Poisson成分ではない。E_(1/2)は標準成分と型(3,3)の一成分・型(2,3)の二成分の計四者に入り、E_(1/7)も実際の二変数有理退化により新Ga3成分に含まれる。E_νの開軌道点p_ν+η_νでは、H軌道を除く法接空間が23／26次元となる。半中央では以下の正9変数モデルへ進み、第七中央では全二次障害を決定した。残る全局所枝と中央の分岐した弧を優先課題とする。23／26は法接空間の次元であり、局所次元や全枝の分類を与えるものではない。詳しくは [PJ中央の実積分](notes/mixed_pj_integrated.md) を参照。成分数の下界は33である。

**半中央方向の実際の全成分捕捉。** 負重みを持つ横断空間でも、弧の重みと消失次数の比を用いて全正重み部分へ縮約できる。23法変数の半中央点では全正9変数を保持し、完全idealを

`(AV−eS, BV−eR, pV, q(e(2e−p−q)−V))`

と表示した（zは自由）。被約で、A7一枝・A5三枝・2×3階数1以下行列錐×A1の五素枝に分解する。最大A7の飽和は標準27次元成分内の26次元既約部分多様体で、明示的なCartan縮約により包含を証明した。指定点の全接が27なので、全完成局所環はC[[u1,…,u27]]、通過成分は標準成分だけである（[標準成分への同定](notes/mixed_pj_half_standard.md)）。行列錐の枝の指定点では、全4法方向を有理族へ積分して全完成局所環C[[u1,…,u26]]を得た。この唯一成分は一般G/H軌道21/22・一般安定化群Ga³・rank6を持ち、既知の他成分と全て異なる。P0〜P3の全体はC_st、P4の全体は型(3,3)成分に入る。各枝の特殊部分を通る全成分は未決であり、五素枝を五つの全成分とは数えない（[全正重みモデル](notes/mixed_pj_half.md)、[縮約の一般定理](notes/mixed_positive_capture.md)）。

標準成分への包含はA5枝P1/P2/P3の全体にも成立し、P3の指定点も全局所環C[[27]]である。P1/P2の指定点では標準成分自体は滑らかだが全Poissonスキームは特異で、全局所次元27・全接28・二次法ideal(a1z)を持つ。正重みの実直線は標準成分の外へ出るので、この二点には別の全成分も通る。この二点での27次元成分はC_stだけであり、全ての非標準成分は各正直線の非零点へ捕捉される。その点の全法接空間は5次元で、二次idealは一つの平方、全局所次元は26以下である。s2では以下の第二型(2,3)成分が唯一であり、r2を通る全既約成分はC_stとこの成分の二つに尽くされる。第一側も独立の全族恒等式により同様に尽くされる。r1/r2自体の全完成環はC[[v1,…,v25,u,d,z]]/(uz,zd²)であり、二つのprimary成分の交わりはC[[v1,…,v25,d]]/(d²)。全nilradicalはzdで生成され平方零で、埋込素idealはない（[全境界環](notes/sixfold_boundary_completion.md)）。

**異なる安定化行列型による第二のGa³成分。** s2の全5法二次障害は平方一本で局所次元≤26となる。一方、固定Ga³を保つ三次の四パラメータPoisson族とH軌道の微分は26次元を張る。上下界の一致から26次元成分C_{26,Ga³,2}^{(2,3)}を得た。一般rank6・G/H軌道21/22は先のGa³成分と同じだが、安定化行列空間の総像・共通核の次元が(2,3)で、先の(3,3)と異なる。四変数族に第五方向の多項式一次厚みを構成し、指定点の全完成局所環を **C[[u1,…,u26,d]]/(d²)** と決定した。通過成分は唯一、被約台は滑らか26次元、この成分に沿う一般重複度は2である。r2もこの成分とC_stの交点となり、E_(1/2)はC_stと三つのGa³成分の四重交叉に含まれる（[三次族と成分性](notes/mixed_pj_half_two_component.md)）。

**型(2,3)にはもう一つの成分がある。** s1でも四法方向を原点正則な有理族へ積分し、26次元成分C_{26,Ga³,1}^{(2,3)}を得た。両者は一般階数・軌道次元・安定化群の埋込み型まで共通するが、同じ成分ではない。第二族が入る正規化群不変の25次元線形空間L2と旗多様体上のproper incidenceを使い、第一基点の非所属で分離した。これにより下界33が得られる。両基点で全接27、局所次元26。第一側にも次数34の第五接方向を全四族上に構成し、全Jacobi恒等式と横断rank27から全完成環C[[u1,…,u26,d]]/(d²)、唯一成分・一般重複度2を決定した。r1を通る全成分もC_stと第一成分の正確二つである（[第一族と成分の分離](notes/mixed_pj_half_one_component.md)、[第一点の全二重構造](notes/sixfold_local_completion.md)）。

**型(3,3)成分の一般模型と第七中央方向。** この成分の一般点は、一定のGa³に固定された24次元空間の14二次式を解く有理A14模型とG作用で与えられる（[固定有理模型](notes/ga3_geometry.md)）。この模型から二変数有理族を構成し、E_(1/7)全体を新成分へ含めた（[実際の退化](notes/ga3_seventh_degeneration.md)）。元の第七中央点では全26法変数の36二次障害の根基が、次元16,16,15,15,13,12,12,11の八素枝となり、全局所次元は26〜34である。補助点q30では全8法変数の五次初期idealまで決定した。新しい五次条件は六単項式、法Hilbert関数は(1,8,34,96,214,404)であるが、根基は(x5,x6,x7)のままで局所次元26〜27は改善されない。六次以上または全族の幾何による判定が残る。これらは全高次枝の分解・唯一性を与えない（[第七中央の局所問題](notes/mixed_pj_seventh_local.md)、[全五次局所計算](notes/sixfold_q30_completion.md)）。

**可換冪零二族の軌道分類。** A2/A3の一般G/H軌道は三パラメータ(a,b,c)をW(D3)（置換と偶数個の符号変更）で割って記述できる。最大階数部分では旗を内在的に復元し、第二Cauchy成分が非退化・第一成分行列Aが可逆な部分の全軌道をK=AJAᵀJのJordan型とδ=det Aで分類した。固有値が重なる場合も含む。β非退化部分のPoisson階数条件も全Aで決定した。一般全接65/61、相対法44/40、全相対idealの通常次数上限7を得たが、idealの分解・除外した特殊層は残る（[軌道と相対問題](notes/abelian_generic.md)）。

最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex)。正本はこのリポジトリの main。

| 明示した既約成分 | 個数 | 次元 | 一般階数 | 一般の安定化Lie環の次元 | 一般軌道の商の次元 |
| --- | ---: | ---: | --- | ---: | ---: |
| 標準構造＋Cartan twist の G 飽和閉包 | 1 | 27 | 6 | 4 | 7 |
| 4パラメータ有理族とH作用の成分 C_27,6 | 1 | 27 | 6 | 1 | 4 |
| 5次元 Plücker 線形系からの階数2成分 | 1 | 26 | 2 | 0 | 2 |
| 線形系成分のCauchy反転 | 1 | 26 | 6 | 0 | 2 |
| 二つの純126次元表現内のCG・楕円型成分 | 2 | 26 | 6 | 0 | 2 |
| Bring曲線からの混合成分 | 1 | 26 | 6 | 0 | 2 |
| 可換冪零安定化群を持つ混合成分 | 1 | 26 | 6 | 4 | 6 |
| 純20次元成分からの階数4混合成分 C_4 | 1 | 26 | 4 | 未決 | 未決 |
| 一般Ga³・安定化行列型(3,3)の成分 C_{26,Ga³} | 1 | 26 | 6 | 3 | 5 |
| 一般Ga³・行列型(2,3)の二成分 C_{26,Ga³,i}^{(2,3)}、i=1,2 | 2 | 26 | 6 | 3 | 5 |
| 純20次元成分からの二次族 C_25,4 | 1 | 25 | 4 | 2 | 3 |
| 純20次元成分からの有理族 C_25,4^nl | 1 | 25 | 4 | 2 | 3 |
| 有限安定化群と射影開軌道を持つ C_25,fin | 1 | 25 | 4 | 0 | 1 |
| 一般重複度4の成分 C_25,6 | 1 | 25 | 6 | 2 | 3 |
| 単矢印の r 型 | 4 | 25 | 6が3個、4が1個 | 3 | 4 |
| 二矢印の r 型 | 12 | 24 | 6が7個、4が5個 | 2 | 2 |
| 一般重複度8の成分 C_23,nr | 1 | 23 | 4 | 2 | 1 |

次元はスカラー倍を同一視しないアフィン Poisson スキームの次元。成分性は全252方向のJacobi線形化、二次・四次障害による局所次元上界、整数・有限体の非零小行列式を用いて証明する。17個の r 型成分の相違は、一般安定化トーラスの中心化群と非零ウェイト支持の D5 軌道で判別する。

十の26次元成分のうち四つは、線形系の錐とその反転、および二つの純Heisenberg不変五次曲線のG飽和として構成する。純二成分は順向き・逆向きのCremmer–Gervais点を通り、全次数5の多項式族がその全局変形を与える。各CG点は全Poissonスキームの滑らかな点で、そのZariski開近傍はG作用と三パラメータ族で覆われる。純二成分は、次数5の直線束からの楕円FO族とその転置族にも一致する。さらに、次数5のstable bundleからのFO族の閉包を、任意の正の階数についてすべて同定した。

| 束の階数 r の5を法とする剰余 | FO族の閉包 | 一般Poisson階数 |
|---:|---|---:|
| 1 | 純＋成分 C_+ | 6 |
| 2 | 反転Gaussian成分 C_ref | 6 |
| 3 | Gaussian成分 C_rat | 2 |
| 4 | 純−成分 C_- | 6 |

同定にはlevel 5付きの族のP¹への降下、H5固定スキームの完全分解、射影空間へのFO構造の自然性を用いる。逆球面twist T_O⁻¹による普遍拡張で束の階数を5増やしても、FO構造はG作用と非零スカラー倍を除いて保たれる。従って表は任意の正整数r（gcd(r,5)=1）に適用される。固定楕円曲線の明示パラメータ対応は残る課題である。

Bring成分は、種数4のBring曲線

\[
(w-2)(w-4)^2+4t^5(w-6)=0
\]

でパラメータ付けられる混合族から得た。これは次数15の完全線形系でHeisenberg固定空間の射影化へ埋め込まれる。この曲線はGaussian族の基底楕円曲線に非零2-torsionを付加したmodular curveでもある。一般点の安定化群はH5の25元、射影安定化群は50元。一般の射影Poisson構造の同型条件はパラメータが同じA5軌道に属することであり、粗商は B/A5≅P¹、Bからの一般次数は60である。

成分 C_nil は、純20次元成分の開軌道代表qと、その4次元可換冪零安定化Lie環aを用いた q+ρ(Λ²a) のG飽和閉包である。一般軌道次元20、一般安定化群の単位成分はG_a⁴、一般階数6。18変数の二次障害idealの次元が6以下であることを、30個の厳密なideal所属恒等式から証明する。

成分 C_4 は、同じqからの六パラメータ多項式族のG飽和閉包である。全パラメータについてJacobi恒等式と6次Pfaffianの消滅を整数係数で確認し、一般階数4を証明した。軌道込みの微分階数26と、指定標本の全Poisson接空間次元26から成分性を得る。この標本は滑らかで軌道次元22だが、一般軌道次元は未決。D20は C_nil と C_4 の両方に含まれる。

さらに、qからの五パラメータ二次族は、一般階数4の25次元成分 C_25,4 を与える。18変数の二次障害idealを局所化した次元上界5を19本の厳密な所属恒等式で証明し、被約成分の接錐の等次元性と合わせて成分性を得る。軌道次元22の点を持つため、既知の25次元r型四成分（全点の軌道次元21以下）と異なる。D20はこの成分にも含まれる。

第二の25次元・階数4成分 C_25,4^nl の成分性は、D20の開軌道点qの二次障害を x5*x11≠0 上で二つの5次元有理グラフへ消去して証明した。C_25,4との相違は、共通の一般安定化Lie環の正規化群が作用する商における像の次元8と7以下の違いで判別する。両成分の一般軌道次元は22、一般安定化群の単位成分はGa²と決定した。

C_25,fin は混合最高点の二つの次数8方向から得た点pを通る。pの軌道次元24、全Poisson接空間次元25であり、残る一方向を次数6の多項式族へ延長した。軌道と族の微分が25次元の接空間を張るため、pは新しい25次元成分の滑らかな点である。全族の一般階数は4、一般アフィン軌道商は1次元で、射影化はPGL5の稠密開軌道を持つ。具体的な有限安定化群と全境界は未決である。

**33は正確な総数ではなく、証明済みの下界。** 次元別には27次元2個・26次元10個・25次元8個・24次元12個・23次元1個。混合成分の尽性には、実際の縮約で得た各族・残る代表の全局所枝と、既知混合31成分との対応を決める必要がある。混合94変数idealの巨大な一括分解は必須手順にしない。純42・38変数idealの全面的なGröbner分解も不要になった。D20の開軌道点の18変数二次障害錐の根基は6次元3枝と5次元4枝へ分解済みだが、高次障害を含む局所Poissonスキームの尽性とは異なる。

混合94変数の最高二次数だけを残す13変数閉部分は、48二次式と15三次式で定義される。その被約部分をA⁵∪A³∪A³∪A¹へ完全分解し、A⁵⊂C_25,fin、A¹⊂C_23,nrを決定した。制限スキーム自体の位数3冪零元と、全方向の局所計算によるC_23,nrの横断長さ8は別の結果である。二つのA³枝の包含先もC_25,6、C_27,6と決定した。最低次数の7変数閉部分は、全高次補正後にDelta=y2(y4-y5)−y0*y6を用いて根基(Delta)と決定でき、被約部分は6次元。こちらの制限環にもDelta²≠0、Delta³=0がある。二つの閉制限の解析を、四中心での全局所枝の尽性の代用にしない。

固定最大トーラス T の不変部分は、共通の A⁶ に沿って交わる **12個の A⁷ の被約和**であり、Cohen–Macaulay。12という数は全 Poisson スキームの成分数ではない。標準7次元族では階数2・4・6の軌跡と退化因子も明示した。

Heisenberg全固定スキームは、**12個の A³、4個の有理正規五次曲線の錐、1個の次数15・種数4のBring曲線の錐の被約和**で、計17成分を持つ。各素idealの交わりと23個のJacobi二次式のidealが一致することを有理数上で確認した。これは固定部分の完全分類であり、全Poisson成分の尽性とは異なる。

**純二表現内の被約成分の尽性は証明済み。** 純−の階数4模型の19変数二次障害idealを、15次元線形素idealと9次元素idealの交わりとして決定した。既知C_-とD20の接錐を用いて、模型の近傍では高次の局所idealまで被約和に一致すると証明する。純＋の階数4模型は純接空間26次元で滑らか。階数2は共通因子の大域化で尽くし、純＋では三つの非零軌道、純−ではD20内のF14となる。証明と残るスキーム構造は [純尽性ノート](notes/pure_exhaustiveness.md) を参照。

また、射影空間 P⁴ の全局bivector空間への自然な線形射影がPoisson構造を保つこと、純二表現のJacobi条件の関係、最小twistからの因子分解可能な構造の分類を得た。純 W_- 内の20次元成分は一般階数4でGの開軌道を持つが、全Poissonスキームの既約成分ではない。

階数2成分は cone Gr(5,10) に同型。一般の葉は次数5 del Pezzo曲面から共通の反標準楕円曲線を除いたもの。標準成分との cycle 点では、その基底曲線が五角形に退化する。全階数2構造がこの成分に属するわけではない。

## 現行資料

- [研究方針](00_research_plan.md)：全分類の達成基準、優先課題、一般原則と保存許可。
- [公表用主原稿](papers/poisson-gr25.tex)：定理、証明、明示式、計算証明書の意味。
- [研究ノート](notes/research_notes.md)：障害、次の具体的な計算、本文外の有効な構成。
- [先行研究比較](notes/literature.md) と [BibTeX](papers/references.bib)：一次資料、定理の適用範囲、訂正情報。
- [再現手順と検証範囲](REPRODUCIBILITY.md)。
- [純部分の尽性](scripts/verify_pure_exhaustiveness.py)、[第二の25次元階数4成分](scripts/verify_nonlinear_rank_four.py)、[有限安定化群の25次元成分](scripts/verify_mixed_finite_stabilizer.py)、[二次障害錐の七枝](scripts/verify_quadratic_branches.py)。各計算に同名のJSON証明書がある。
- [四つの実際の線形Poisson族](notes/mixed_fixed_atlas.md)：全240座標の非負縮約による全成分の捕捉。
- [二次元固定族](notes/mixed_center_b.md)：P1による全軌道分類、三つの実際のA7への縮約、共通する四つの21次元冪零族。
- [二つの三次元固定族](notes/mixed_fixed_pencils.md)：四A1族・六点による全代表と接空間・Poisson階数の全層。
- [P_Jの相対法方向](notes/mixed_pj_relative.md)：全56変数・通常次数≤18の有限模型、P1⊔P1⊔P4と両端の縮約、中央P1と特殊値の未決問題。
- [PJ中央の通常三次jet](notes/mixed_pj_cubic.md)：全2χ核を含む三次条件、三つの可能方向、分岐した法錐方向を排除できない理由。
- [PJ中央の実積分](notes/mixed_pj_integrated.md)：二つの多項式族と17次元軌道閉包、四21族との非包含、中心外積による18次元軌道閉包への拡大。
- [半中央の全正重み模型](notes/mixed_pj_half.md) と [標準成分への同定](notes/mixed_pj_half_standard.md)：五素枝、P0〜P3の全標準包含、P4の型(3,3)成分への包含、P1/P2標本からの全非標準成分の捕捉。
- [第二境界成分と全二重局所環](notes/mixed_pj_half_two_component.md) と [第一境界成分・二成分の分離](notes/mixed_pj_half_one_component.md)：二つの型(2,3)成分、両基点のC[[26,d]]/(d²)、r1/r2の各正確二成分、E_(1/2)の四成分共通部分。第一点の完成は [全二重構造](notes/sixfold_local_completion.md) を参照。
- [Ga³固定有理模型](notes/ga3_geometry.md)、[第七中央の全局所問題](notes/mixed_pj_seventh_local.md)、[第七軌道閉包の成分帰属](notes/ga3_seventh_degeneration.md)。
- [可換冪零二族の軌道分類](notes/abelian_generic.md)：内在的な旗復元、全行列の階数条件、可逆Jordan層、一般44/40相対問題。
- [孤立代表の局所問題](notes/mixed_isolated_point.md)：二A7または中央P1への捕捉、中央閉切断の完全idealと方向排除不能の反例弧。
- [法錐の四中心と最低次数の閉部分](notes/mixed_fixed_directions.md)：全成分を捕捉する定理、七つのblow-upチャート、特殊パラメータと飽和。
- [25次元・階数6成分](notes/mixed_rank_six.md) と [27次元・階数6成分](notes/mixed_rank_six_27.md)：有理族・成分性・二つのA³枝の包含。
- [混合部分の研究ノート](notes/mixed_classification.md)：新成分の構成と94変数問題の次の着手方法。
- [最高二次数の13変数部分](notes/mixed_high_weights.md) と [検証コード](scripts/verify_mixed_high_weights.py)：四線形枝の被約分解、19本の三乗所属恒等式、四枝の大域成分への包含先。
- [一般非被約な23次元成分の検証](scripts/verify_nonreduced_component.py)：全252方向のJacobi階数、23軌道方向を除く13二次障害、全三次単項式の所属と横断Artin環の長さ8。
- [全トーラス不変部分の検証](scripts/verify_torus.py)、[基本四族の成分性の検証](scripts/verify_components.py)、[17成分と追加点の検証](scripts/verify_bd_components.py)。
- [基本四族の証明書](certificates/components.json)、[17成分と追加点の証明書](certificates/bd_components.json)。明示式・入力・小行列の添字・有理核関係を保存。
- [Heisenberg固定部分と四つの26次元成分](scripts/verify_heisenberg_families.py)、[CG全局変形](scripts/verify_cg_deformations.py)、[CGとHeisenbergの明示同定](scripts/verify_cg_heisenberg.py)。
- [Bring成分](scripts/verify_genus4_component.py)、[Heisenberg全固定部分](scripts/verify_heisenberg_decomposition.py)、[純部分の構造](scripts/verify_pure_structure.py)、[純20次元成分と混合変形](scripts/verify_pure_twenty.py)、[可換冪零安定化群の成分](scripts/verify_nilpotent_component.py)、[26次元・一般階数4の成分](scripts/verify_rank_four_component.py)、[25次元・一般階数4の成分](scripts/verify_rank_four_twenty_five.py)。
- [純部分と射影空間のノート](notes/pure_structure.md)。
- [楕円族とČech式](scripts/verify_elliptic_component.py)、[三つの局所問題](scripts/verify_borel_reduction.py)、[楕円幾何ノート](notes/elliptic_geometry.md)。各検証に対応するJSONを `certificates/` に置く。

標準＋Cartan族、Euler contraction・制限写像、楕円曲線からのFO構成は既知の入力。具体的な網羅性・成分性は本稿に証明を置くが、先行性の包括的な最終確認は未了。形式証明・外部査読は未実施。

## 再生成

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_intrinsic_reduction.py
python3 scripts/verify_intrinsic_fourfold.py --singular Singular
python3 scripts/verify_fourfold_rank_two_local.py
python3 scripts/verify_fourfold_open_orbits.py
python3 scripts/verify_fourfold_quartic_components.py
python3 scripts/verify_fourfold_quartic_ten_component.py
python3 scripts/verify_fourfold_quartic_classification.py
python3 scripts/verify_fourfold_quadratic_classification.py --singular Singular
python3 scripts/verify_fourfold_nilpotent_corrections.py
python3 scripts/verify_fourfold_zero_covariant_corrections.py --singular Singular
python3 scripts/verify_fourfold_affine_components.py
python3 scripts/verify_fourfold_residual.py
python3 scripts/verify_fourfold_rank_four_local.py
python3 scripts/verify_fourfold_rank_two_degree.py
python3 scripts/verify_fourfold_quadratic_rank_two.py --singular Singular
python3 scripts/verify_fourfold_rank_two_geometry.py
python3 scripts/verify_intrinsic_fivefold.py
python3 scripts/verify_fivefold_zero_decomposition.py
python3 scripts/verify_fivefold_zero_global.py
python3 scripts/verify_fivefold_one_branches.py
python3 scripts/verify_fivefold_radical_fixed.py --singular Singular
python3 scripts/verify_fivefold_full_local.py --singular Singular
python3 scripts/verify_fivefold_constant_strata.py
python3 scripts/verify_sixfold_intrinsic_step.py
python3 scripts/verify_sixfold_local_completion.py
python3 scripts/verify_sixfold_boundary_completion.py
python3 scripts/verify_sixfold_q30_completion.py
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
python3 scripts/verify_bd_components.py
python3 scripts/verify_heisenberg_families.py
python3 scripts/verify_cg_deformations.py
python3 scripts/verify_cg_heisenberg.py
python3 scripts/verify_elliptic_component.py
python3 scripts/verify_borel_reduction.py
python3 scripts/verify_genus4_component.py
python3 scripts/verify_heisenberg_decomposition.py
python3 scripts/verify_pure_structure.py
python3 scripts/verify_pure_twenty.py
python3 scripts/verify_nilpotent_component.py
python3 scripts/verify_rank_four_component.py
python3 scripts/verify_rank_four_twenty_five.py
python3 scripts/verify_nonlinear_rank_four.py
python3 scripts/verify_pure_exhaustiveness.py --singular Singular
python3 scripts/verify_mixed_finite_stabilizer.py
python3 scripts/verify_mixed_high_weights.py
python3 scripts/verify_nonreduced_component.py
python3 scripts/verify_mixed_fixed_directions.py
python3 scripts/verify_mixed_low_weights.py
python3 scripts/verify_mixed_branch_a.py
python3 scripts/verify_mixed_branch_b.py
python3 scripts/verify_mixed_fixed_atlas.py
python3 scripts/verify_mixed_isolated_point.py
python3 scripts/verify_mixed_center_b.py
python3 scripts/verify_mixed_center_b_retractions.py
python3 scripts/verify_mixed_fixed_pencils.py
python3 scripts/verify_mixed_pj_relative.py
python3 scripts/verify_mixed_pj_cubic.py
python3 scripts/verify_mixed_pj_integrated.py
python3 scripts/verify_mixed_pj_half.py
python3 scripts/verify_mixed_pj_half_standard.py
python3 scripts/verify_mixed_pj_half_boundary.py
python3 scripts/verify_mixed_pj_half_two_component.py
python3 scripts/verify_mixed_pj_half_two_thickness.py
python3 scripts/verify_mixed_pj_half_one_component.py
python3 scripts/verify_mixed_pj_half_four.py
python3 scripts/verify_ga3_fixed_chart.py
python3 scripts/verify_mixed_pj_seventh_local.py
python3 scripts/verify_mixed_pj_seventh_probe.py
python3 scripts/verify_ga3_seventh_degeneration.py
python3 scripts/verify_abelian_generic.py
python3 scripts/verify_mixed_isolated_borel.py
python3 scripts/verify_mixed_rank_six_thickness.py
python3 scripts/verify_quadratic_branches.py --singular Singular
latexmk
```

Heisenberg全固定部分、純−の19変数障害idealの一致、18変数二次障害錐の根基分解にはSingular 4.4.1も用いる。詳細は再現手順を参照。
固定族の全パラメータ層別とPJ中央の計算にはSymPy 1.14.0、C_25,6の厚みおよびPJ中央の有理関数計算にはpython-flint 0.9.0を用いる。

LuaLaTeX・latexmk・BibTeX・日本語フォントを含む TeX Live / MacTeX を使用する。出力は `build/poisson-gr25.pdf` と同じ場所の SyncTeX。PDFと組版中間物はGitで追跡しない。VS Codeではリポジトリ全体を開き、推奨のLaTeX Workshopレシピを使う。

研究全体の入口：[research-hub](https://github.com/uedakazushi/research-hub)。
