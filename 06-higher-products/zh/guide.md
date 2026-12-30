# 证明索引

[首页](README.md) · [离线阅读和互动实验](../reader.html) · [复核说明](verification.md)

每篇证明标出依赖。第一次来，建议读“从第一分出发”、整数球和第 360 阶的故事。若关心固定扣减的波动，可以直接从“每对先扣半分”进入。

## 从第一分出发

- [首页](README.md)　问题、主要发现和边界。
- [研究导读](discovery.md)　从取整走到独立抽样，再看星形回归与幂次问题。
- [最坏等待与全部等号](proofs/gaps.md)　任意阶的平移加法不等式。
- [原题的四个原子](proofs/pair_duality.md)　涨幅与等待的可交换联合律。
- [整数距离的覆盖数](proofs/metric.md)　整数倍放大仅五处例外。
- [初段、有限算法与临界窗](proofs/finite.md)　对数凸优化、最初两段和固定超额。
- [小目标的严格增益](proofs/low_gaps.md)　把一笔增量分配给许多条边。
- [一单位增益与整数左极限](proofs/one_gaps.md)　第二段加法和普适跳高下界。
- [整数前的完整星](proofs/left_gap.md)　当阶数接近总和，所有得分元组共享一组坐标。

## 从整数跳跃走到概率极值

- [相变与两种最优分布](proofs/iid_small.md)　所有样本数至少为三时，把任意分布归约到一个交点。
- [两项的尾概率](proofs/iid_pair.md)　绝对值排序、单调投影与全部等号。
- [二点分布与交点漂移](proofs/iid_binomial.md)　二项尾只留下两个端点，交点随样本数严格下降。
- [交点处的小取值分支](proofs/iid_low.md)　负跳候选的唯一性与积分下界。
- [倾斜与统一分界](proofs/iid_tilt.md)　控制第三阶矩，用同一直线分开两个积分。
- [交点处的大取值分支](proofs/iid_high.md)　正跳候选的唯一性与统一证明。
- [固定样本数的稳定性](proofs/iid_local.md)　两种候选附近的局部估计。
- [统一稳定性与最佳指数](proofs/iid_uniform.md)　从两个样本到无穷可分极限，全体正门槛共用一个常数。
- [多道门槛共用一组样本](proofs/iid_multiple.md)　全部均摊或只留一道，任意样本数、至少三道门槛。
- [两道门槛与两次抽样](proofs/iid_two_pair.md)　把两组独立样本合并，随后在半整数上计数。
- [两道自由门槛的任意样本数](proofs/iid_two_focus.md)　合并样本后再拆出大取值，用截断正部控制余下风险。
- [漏项数固定时的过渡](proofs/fixed_window.md)　有限样本的平移修正、倍增等式和窗口右端的精确阶梯。
- [固定漏项数与平方预算超图](proofs/star_fixed.md)　两个概率分支怎样确定完整星首次失效的整数层。
- [固定漏项数的精确表](proofs/star_fixed_second.md)　极限主项之下，最后一分可以由有限比较确定。
- [只漏两项时的七次跳跃](proofs/star_pair_second.md)　刚被超过的完整星，下一层有时又会反超。
- [完整星会回来几次](proofs/star_return.md)　回归最多一次，漏 6、8、10 项时分别改变规律，给出每一类的频率。
- [平方预算下的极值超图](proofs/quadratic_edges.md)　逐边修正、两种形状各自胜出的自然密度和有理线性无关。
- [漏项数增长时的完整星](proofs/star_transfer.md)　从泊松极限到有限阶逐分精确。
- [第二层台阶和首次反超](proofs/star_secondary.md)　大小中心混用、四个候选整数与偏移分布。

## 从平方和改成幂次预算

- [两次抽样的幂矩预算](proofs/power_pair.md)　任意大于一的幂次下，团与星的精确切换。一般严格凸预算有三点反例。
- [幂次预算的二点分布](proofs/power_binomial.md)　全部中间命中数严格落后，临界幂次与交点漂移。
- [任意支撑的幂次预算](proofs/power_tail.md)　平方附近与充分大的幂次下，两种最优者的统一定理。
- [从均值到幂矩](proofs/power_near_one.md)　所有样本数共用的右邻域，按一次命中分组和条件化。
- [负向倾斜与矩比较](proofs/power_low.md)　用加权分布的方差控制交点的反例。
- [三至五次抽样的并列排除](proofs/power_high.md)　交点的移动展开法，覆盖低阶剩余幂次。

## 无穷可分极限

- [从跳幅接触到全部等号](proofs/id_variation.md)　单门槛定理与两种泊松跳跃，汇总见第七节。
- [泊松倾斜](proofs/id_tilt.md)　双向跳跃与三阶矩。
- [给超过门槛的部分计价](proofs/id_tensor.md)　张量化不等式与不依赖枚举的判据。
- [多道门槛的精确公式](proofs/id_multiple.md)　全部门槛均摊或只留最后一道，最优形状只切换一次。
- [两道自由门槛](proofs/id_two.md)　拆出大正跳，用独立双块估计排除中间分配。
- [单向跳跃与另一种交点判据](proofs/id_oneside.md)　覆盖混合跳跃的有限核验路线。
- [单门槛的另一条证明](proofs/id_single.md)　两条泊松曲线、切线与极值条件。
- [两种幅度的混合](proofs/id_mixed.md)　正负各一种跳幅的直接比较。
- [四种整数跳幅](proofs/id_lattice.md)　格点分布的精确过渡与有限逼近。

## 任意阶的答案

- [全阶公式与四列门槛](proofs/all_orders.md)　直接计算入口。
- [三重积完整表](proofs/triple_exact.md)　59 个固定见证与两行平分。
- [主体结构与半项公式](proofs/higher.md)　连续上界、集中、有限尾部和第四支。
- [平台与跳跃的反射对偶](proofs/higher_jumps.md)　局部过程和跳点频率的前两项。
- [升阶后的聚集和慢漂移](proofs/order_limit.md)　先让总和趋于无穷，再让阶数增大。
- [同步升阶的反例](proofs/dense_order.md)　固定阶结论的适用边界。
- [显式起点一　主群](proofs/effective_bulk.md)　用质量分箱和整数间隔替代抽取子列。
- [显式起点二　尾部](proofs/effective_tail.md)　如何把会改变取整的偏差留下。
- [显式起点三　候选比较](proofs/effective_compare.md)　保证字典顺序和实际顺序一致。

## 为什么线性总和就够了

- [线性起算点](proofs/linear.md)　连接整套证明，五支表最终只需常数乘阶数。
- [表最后一次下降](proofs/linear_barrier.md)　保留历史最佳值所能解释的全部障碍。
- [十项进位超过所有旧纪录](proofs/outside_barrier.md)　把临界比再推远万亿分之零点六。
- [第四支在有限斜率下的比较](proofs/dense_half.md)　半项与一项任意倍率的预算。
- [第二支奇数行的局部最优](proofs/odd_barrier.md)　保留二次得分时，十项构造还能改进吗？
- [可带入有限常数的进位界](proofs/signed_finite.md)　何时允许普通项的一部分低于基准。
- [把整数前的平台推到正确量级](proofs/star_scale.md)　只漏两项时的精确临界比例。
- [阶数紧随总和时的阶梯](proofs/dense_edge.md)　整数两边，遗漏的项数也同时增长。
- [同步升阶的变分公式](proofs/dense_variation.md)　固定总和与阶数之比，可能出现两种不同极限。
- [为什么高斯余量不能最优](proofs/dense_attainment.md)　格点逼近把分散的一部分总和重新集中。
- [从极限回到逐分精确](proofs/dense_transfer.md)　相切的两条曲线何时能在有限阶逆序。
- [乘积为何集中](proofs/linear_bulk.md)　不放回抽样、指数时钟与整数标签。
- [另一条证明与精确稳定性](proofs/linear_saddle.md)　给定整条极限分布，需要损失多少分。
- [主群里的正负偏差](proofs/linear_labels.md)　控制外项和半项的数目。
- [截断误差与真实损失](proofs/linear_tail.md)　保留有界个特殊点和所有的低阶得分。
- [双项、半项与平分](proofs/linear_half.md)　拆掉双项时的抵消与平分的唯一例外。
- [五支的逐项比较](proofs/linear_compare.md)　低阶条件如何限制高阶得分。
- [负偏差与带符号计数](proofs/linear_signed.md)　从一条进位边的补集里找出缺分。

## 三阶的逐支证明

- [二次分数如何进入三次](proofs/triple.md)　通用搜索界与第六支完整证明。
- [第一支](proofs/triple_one.md)　特殊三项与两个根号 2。
- [第二支](proofs/triple_two.md)　十三个构造，最窄两步只差约万分之一。
- [第三支](proofs/triple_three.md)　三个余类及扩大预算后的最后一跳。
- [第四支奇数行](proofs/triple_four.md)　平分失效时的有限表。
- [第五支](proofs/triple_five.md)　整数部分的简化与三重进位。

## 从四阶到所有阶

- [第一、四支与最长平台](proofs/quartic_14.md)　全部层级的最长间隔。
- [第二支的四阶表](proofs/quartic_2.md)　三道新门槛都来自同一个坐标。
- [第三支的全阶刚性](proofs/quartic_3.md)　三阶打平后所有阶都打平。
- [第五、第六支](proofs/quartic_56.md)　移除引理和只在四阶才打破的平局。
- [第 360 阶的新跳点](proofs/high_order.md)　第二支的零增量区间。
- [偶数行的三个大项](proofs/all_two_even.md)　一列无限门槛及相交族。
- [偶数行的六个大项](proofs/all_two_six.md)　两种同步进位及全局可见性。
- [奇数行的中段](proofs/all_two_middle.md)　五个大项为何不再进位。
- [奇数行的末段](proofs/all_two_odd.md)　第五阶的新门槛与终止。

## 改变每一分的门槛

- [每对先扣半分](shift.md)　这一方向的导读。
- [一般门槛的尺度](scale.md)　按坐标质量抽样，化成单变量极值。
- [第一次换掉 1](critical.md)　正、反方向的共同临界尺度。
- [十四个原子参数](proofs/critical_law.md)　逐行损失、全分布和有限证书。
- [十四个参数的另一核查](proofs/atom_checks.md)　另一种截断及概率核算。
- [固定扣减的结构定理](rigidity.md)　四点差分，整数标签和一维搜索。
- [有理数三分律](arithmetic.md)　分母奇偶和整除条件。
- [半单位的四倍区间](half.md)　两根竞争。
- [有界损失与最优图](proofs/bounded.md)　局部阶梯、锐常数与千行证书。
- [平方根分支的分布](proofs/odd_square.md)　概率支撑和全部极限点的区别。
- [偶分母和一整段指数](proofs/even_law.md)　大分母、漂移以及稠密零测集。

## 固定或抽取无理参数

- [指数 14/23](proofs/irrational.md)　两次整数逼近和次群规模。
- [三层变分](proofs/secondary.md)　比首项更细的两次修正。
- [参数抽样的分布约束](proofs/parameter_law.md)　极限的绝对连续性与尾部。
- [逐个参数的上下界](proofs/exponent_bounds.md)　普适下界、有限分母与均值方法。
- [按无理性指数分类](proofs/diophantine.md)　包括二次无理数的有效指数区间。
- [统一上界 8/11](proofs/universal.md)　合并格点、滑动平均和差分。
- [统一上界 5/7](proofs/tangent.md)　同时估计两个方向的振荡。

## 实数总和怎样抽样

- [连续抽样与第四阶发散](proofs/real_metric.md)　候选点、低阶矩和尾概率。
- [弱极限的第四阶](proofs/fourth.md)　极限取矩与取矩的极限不同。
- [小窗里的稀有聚集](proofs/window.md)　抛物线形状和条件概率。
- [只随机化一圈](proofs/local_poisson.md)　极短区间上的完整泊松极限。
- [再缩小抽样窗口](proofs/zoom.md)　窗口尺度与局部漂移。
- [最坏损失](proofs/uniform.md)　实数行上界与无界的归一化损失。

## 计算与复核

- [扣减模型的有限算例](checks.md)　逐项代入与一维模型比较。
- [计算、证书与边界](verification.md)　程序入口、复核范围和未决问题。
