# LEMOS inflowGenerator
LEMOS inflowGenerator是我常用的边界条件生成工具。然而近期发现该代码的执行效率不足，可能与并行核数及合成湍流涡的数量有关。因此，我对该代码进行了修改，以提升其计算性能。
The LEMOS inflowGenerator is a boundary condition generation tool that I frequently use. However, I recently discovered that the code's execution efficiency is insufficient, which I suspect may be related to the number of parallel cores and the number of synthetic turbulent eddies. Therefore, I have modified the code to improve its computational performance.

# Implementation
1. Parallel Communication:

原代码在并行计算时由主进程生成全部合成湍流涡，并通过 scatterList 和 gatherList 进行全局分发。考虑到并非所有进程均需处理该边界条件，重新实现点对点通信机制，替代原有的全局集合通信，从而消除不必要的通信开销。
In the original code, the master process generates all synthetic turbulent eddies during parallel computation and distributes them globally via  scatterList  and  gatherList . Considering that not all processes require handling this boundary condition, I reimplemented a point-to-point communication mechanism to replace the original global collective communication, thereby eliminating unnecessary communication overhead.

2. Eddy Generation Algorithm:

原代码在每轮迭代中于特定采样域内随机生成10个合成湍流涡，并与所有已有涡进行距离判定，若新涡与任一已有涡过近则剔除。实际上，仅需与采样域及其邻近区域内的涡进行对比即可，无需全局遍历。
The original code randomly generates 10 synthetic turbulent eddies within a specific sampling domain during each iteration, and performs distance checks against all existing eddies—discarding new eddies if they are too close to any existing one. In practice, it is only necessary to compare against eddies within the sampling domain and its neighboring regions, rather than traversing the entire global set.

# Validation
新代码包含 doFastUpdate （实际计算使用）和 doComparisonUpdate （数值验证使用）两个函数。 doComparisonUpdate 同时执行原始算法与优化后的算法，分别生成名为 TurbulentStd 和 TurbulentOpt 的湍流脉动速度场，若二者存在差异则报错终止。
The new code contains two functions:  doFastUpdate  (used for actual computation) and  doComparisonUpdate  (used for numerical verification). The  doComparisonUpdate  function executes both the original algorithm and the optimized algorithm simultaneously, generating turbulent fluctuating velocity fields named  TurbulentStd  and  TurbulentOpt  respectively. If any discrepancy exists between the two, the program will report an error and terminate.

# Result
我尚未进行系统的加速比测试，仅列出部分算例日志作为参考。该算例为一个网格规模约800万的射流火焰算例，计算平台为两台配备Intel Xeon Platinum 9242处理器的节点，共192个计算核心。使用了我修改的化学反应求解器，32组分258反应，两个PIMPLE外迭代。我没有仔细验证过加速效果，原代码每个时间步大概8-9秒，新代码每个时间步大概6-7秒。
I have not yet conducted systematic speedup tests; I am only listing partial case logs for reference. This case is a jet flame simulation with a mesh with approximately 8 million cells, running on a computing platform consisting of two nodes equipped with Intel Xeon Platinum 9242 processors, totaling 192 computational cores. I used my modified chemical reaction solver with 32 species and 258 reactions, and two PIMPLE outer iterations. I have not carefully verified the acceleration effect; the original code took approximately 8–9 seconds per time step, while the new code takes approximately 6–7 seconds per time step.

**Standard Implementation**

DILUPBiCG:  Solving for HONO2, Initial residual = 1.21560017889e-07, Final residual = 4.27825298669e-10, No Iterations 1
DILUPBiCG:  Solving for NO3, Initial residual = 2.09003135389e-07, Final residual = 1.11438725392e-09, No Iterations 1
DILUPBiCG:  Solving for HNO3, Initial residual = 1.18664615116e-07, Final residual = 3.87019638418e-10, No Iterations 1
DILUPBiCG:  Solving for h, Initial residual = 1.16965285791e-07, Final residual = 1.55552806424e-09, No Iterations 1
min/max(T) = 293.683342272, 2072.85949404
DICPCG:  Solving for p, Initial residual = 0.00125043098073, Final residual = 1.02216149242e-05, No Iterations 7
limitPressure: max 102017.828108
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.22451559692e-09, global = -6.23227064437e-11, cumulative = 1.29025245395e-08
DICPCG:  Solving for p, Initial residual = 4.27248504738e-05, Final residual = 9.27874935373e-07, No Iterations 5
limitPressure: max 102016.708703
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.15105780716e-10, global = -1.2119364716e-11, cumulative = 1.28904051748e-08
ExecutionTime = 71240.29 s  ClockTime = 72882 s

volFieldValue volFieldValue1 write:
    volIntegrate() of N2 = 0.00870169782204
    volIntegrate() of H = 2.21075055242e-09
    volIntegrate() of H2 = 2.19080794586e-07
    volIntegrate() of O = 1.55062136379e-08
    volIntegrate() of OH = 8.17016700826e-08
    volIntegrate() of H2O = 2.03271669545e-05
    volIntegrate() of HO2 = 4.42790769363e-10
    volIntegrate() of H2O2 = 3.59798231445e-10
    volIntegrate() of O2 = 0.00262157300824
    volIntegrate() of OH* = 2.14606577271e-17
    volIntegrate() of N = 1.17120225054e-10
    volIntegrate() of NH = 3.33928285799e-10
    volIntegrate() of NH2 = 2.41849322769e-09
    volIntegrate() of NH3 = 1.1703127069e-06
    volIntegrate() of NNH = 3.57430568154e-13
    volIntegrate() of N2H2 = 6.90314153557e-11
    volIntegrate() of N2H3 = 1.10232127474e-12
    volIntegrate() of N2H4 = 1.92442971208e-10
    volIntegrate() of H2NN = 3.92402197545e-13
    volIntegrate() of NO = 2.57917987271e-07
    volIntegrate() of N2O = 7.29551035625e-09
    volIntegrate() of NO2 = 1.49086364209e-08
    volIntegrate() of HNO = 2.13532246446e-10
    volIntegrate() of HON = 2.29232441023e-15
    volIntegrate() of HONO = 6.83375265899e-09
    volIntegrate() of H2NO = 4.96199748234e-10
    volIntegrate() of HNOH = 3.1908846009e-12
    volIntegrate() of NH2OH = 7.59116358694e-12
    volIntegrate() of HNO2 = 4.67005478212e-12
    volIntegrate() of HONO2 = 8.47463221596e-10
    volIntegrate() of NO3 = 1.56018861846e-12
    volIntegrate() of HNO3 = 6.99137187421e-10
    
Courant Number mean: 0.00293169504427 max: 0.391921680074
Time = 0.029995s

PIMPLE: Iteration 1
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
[0] Starting inflgen, time = 72882 s
[0] The number of vortons is 18995
[0] Finishing inflgen, time = 72884 s
DILUPBiCG:  Solving for Ux, Initial residual = 2.01691758103e-05, Final residual = 8.91665873173e-08, No Iterations 1
DILUPBiCG:  Solving for Uy, Initial residual = 0.001616829673, Final residual = 7.06193235806e-06, No Iterations 1
DILUPBiCG:  Solving for Uz, Initial residual = 0.00176493918678, Final residual = 7.77702323892e-06, No Iterations 1
Max/Min Unbalanced chemistry integration time: 1235804/1074547
Max/Min Unbalanced chemistry integration time in laminar model: 1263019/1098909
DILUPBiCG:  Solving for H, Initial residual = 5.12150130926e-05, Final residual = 3.78612358219e-07, No Iterations 1
DILUPBiCG:  Solving for H2, Initial residual = 8.88535906308e-06, Final residual = 8.64859896188e-08, No Iterations 1
DILUPBiCG:  Solving for O, Initial residual = 5.45327918631e-05, Final residual = 5.50454692316e-07, No Iterations 1
DILUPBiCG:  Solving for OH, Initial residual = 4.05730770152e-05, Final residual = 2.10364594036e-07, No Iterations 1
DILUPBiCG:  Solving for H2O, Initial residual = 1.28386606631e-05, Final residual = 1.11825988459e-07, No Iterations 1
DILUPBiCG:  Solving for HO2, Initial residual = 5.51109406713e-05, Final residual = 5.46132330216e-07, No Iterations 1
DILUPBiCG:  Solving for H2O2, Initial residual = 4.27030582802e-05, Final residual = 4.62231210385e-07, No Iterations 1
DILUPBiCG:  Solving for O2, Initial residual = 1.08539911078e-05, Final residual = 6.13429512184e-08, No Iterations 1
DILUPBiCG:  Solving for OH*, Initial residual = 7.27780698997e-05, Final residual = 5.14494893937e-07, No Iterations 1
DILUPBiCG:  Solving for N, Initial residual = 6.68606581733e-05, Final residual = 4.35347676382e-07, No Iterations 1
DILUPBiCG:  Solving for NH, Initial residual = 4.09824333717e-05, Final residual = 3.45569101456e-07, No Iterations 1
DILUPBiCG:  Solving for NH2, Initial residual = 3.2965865858e-05, Final residual = 2.70850812283e-07, No Iterations 1
DILUPBiCG:  Solving for NH3, Initial residual = 9.32699111805e-06, Final residual = 1.06177135472e-07, No Iterations 1
DILUPBiCG:  Solving for NNH, Initial residual = 4.36803148238e-05, Final residual = 3.60737318677e-07, No Iterations 1
DILUPBiCG:  Solving for N2H2, Initial residual = 3.60566759607e-05, Final residual = 3.1654318301e-07, No Iterations 1
DILUPBiCG:  Solving for N2H3, Initial residual = 3.98231653484e-05, Final residual = 3.80343844952e-07, No Iterations 1
DILUPBiCG:  Solving for N2H4, Initial residual = 3.12990104457e-05, Final residual = 3.47256428508e-07, No Iterations 1
DILUPBiCG:  Solving for H2NN, Initial residual = 3.38835336689e-05, Final residual = 2.93692604868e-07, No Iterations 1
DILUPBiCG:  Solving for NO, Initial residual = 1.40616135494e-05, Final residual = 2.25450017999e-07, No Iterations 1
DILUPBiCG:  Solving for N2O, Initial residual = 2.58699892979e-05, Final residual = 2.25701993224e-07, No Iterations 1
DILUPBiCG:  Solving for NO2, Initial residual = 3.08808349644e-05, Final residual = 1.67964161322e-07, No Iterations 1
DILUPBiCG:  Solving for HNO, Initial residual = 3.05822690381e-05, Final residual = 2.80896347445e-07, No Iterations 1
DILUPBiCG:  Solving for HON, Initial residual = 5.04821212461e-05, Final residual = 3.20038270062e-07, No Iterations 1
DILUPBiCG:  Solving for HONO, Initial residual = 3.03539523849e-05, Final residual = 3.34473419021e-07, No Iterations 1
DILUPBiCG:  Solving for H2NO, Initial residual = 3.53415935649e-05, Final residual = 3.97439061047e-07, No Iterations 1
DILUPBiCG:  Solving for HNOH, Initial residual = 4.22282861924e-05, Final residual = 3.53366063479e-07, No Iterations 1
DILUPBiCG:  Solving for NH2OH, Initial residual = 3.31242040278e-05, Final residual = 3.57900840021e-07, No Iterations 1
DILUPBiCG:  Solving for HNO2, Initial residual = 4.43684588014e-05, Final residual = 7.305939724e-08, No Iterations 1
DILUPBiCG:  Solving for HONO2, Initial residual = 4.46328764312e-05, Final residual = 4.118628808e-08, No Iterations 1
DILUPBiCG:  Solving for NO3, Initial residual = 8.48850372495e-05, Final residual = 5.89593431237e-08, No Iterations 1
DILUPBiCG:  Solving for HNO3, Initial residual = 4.15217544419e-05, Final residual = 4.81114192425e-08, No Iterations 1
DILUPBiCG:  Solving for h, Initial residual = 1.28141533103e-05, Final residual = 1.12718777954e-07, No Iterations 1
min/max(T) = 293.330523158, 2072.88925457
DICPCG:  Solving for p, Initial residual = 0.00822517033756, Final residual = 2.40440366626e-05, No Iterations 6
limitPressure: max 102137.531289
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 2.97929433175e-09, global = -1.60010871236e-11, cumulative = 1.28744040877e-08
DICPCG:  Solving for p, Initial residual = 7.64599989022e-05, Final residual = 9.25390497217e-07, No Iterations 6
limitPressure: max 102147.076612
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.11375853862e-10, global = 1.15336023697e-11, cumulative = 1.288593769e-08
PIMPLE: Iteration 2
DILUPBiCG:  Solving for Ux, Initial residual = 1.10442084619e-07, Final residual = 6.75492187851e-10, No Iterations 1
DILUPBiCG:  Solving for Uy, Initial residual = 7.06853376976e-06, Final residual = 2.67242740299e-09, No Iterations 2
DILUPBiCG:  Solving for Uz, Initial residual = 7.51363258742e-06, Final residual = 3.10498357187e-09, No Iterations 2
DILUPBiCG:  Solving for H, Initial residual = 4.48627084454e-07, Final residual = 9.35910572704e-11, No Iterations 2
DILUPBiCG:  Solving for H2, Initial residual = 1.14170932319e-07, Final residual = 1.52529484016e-09, No Iterations 1
DILUPBiCG:  Solving for O, Initial residual = 5.62311563232e-07, Final residual = 2.44533547901e-09, No Iterations 1
DILUPBiCG:  Solving for OH, Initial residual = 2.77501012052e-07, Final residual = 5.3462075807e-09, No Iterations 1
DILUPBiCG:  Solving for H2O, Initial residual = 1.2745164443e-07, Final residual = 1.84744577153e-09, No Iterations 1
DILUPBiCG:  Solving for HO2, Initial residual = 6.78910797979e-07, Final residual = 5.49312062782e-09, No Iterations 1
DILUPBiCG:  Solving for H2O2, Initial residual = 5.76496549122e-07, Final residual = 7.00098719268e-09, No Iterations 1
DILUPBiCG:  Solving for O2, Initial residual = 7.87274350701e-08, Final residual = 1.05659319316e-09, No Iterations 1
DILUPBiCG:  Solving for OH*, Initial residual = 7.68935997695e-07, Final residual = 5.30370362264e-09, No Iterations 1
DILUPBiCG:  Solving for N, Initial residual = 7.99137620697e-07, Final residual = 7.80150293701e-09, No Iterations 1
DILUPBiCG:  Solving for NH, Initial residual = 6.21484982529e-07, Final residual = 6.32966164245e-09, No Iterations 1
DILUPBiCG:  Solving for NH2, Initial residual = 4.90663262099e-07, Final residual = 5.55700553623e-09, No Iterations 1
DILUPBiCG:  Solving for NH3, Initial residual = 1.5449560026e-07, Final residual = 2.01387377269e-09, No Iterations 1
DILUPBiCG:  Solving for NNH, Initial residual = 6.95730594761e-07, Final residual = 7.25768929976e-09, No Iterations 1
DILUPBiCG:  Solving for N2H2, Initial residual = 5.70382295416e-07, Final residual = 6.44568944781e-09, No Iterations 1
DILUPBiCG:  Solving for N2H3, Initial residual = 6.21825671976e-07, Final residual = 6.98892027703e-09, No Iterations 1
DILUPBiCG:  Solving for N2H4, Initial residual = 6.21244870144e-07, Final residual = 7.63197708726e-09, No Iterations 1
DILUPBiCG:  Solving for H2NN, Initial residual = 5.46515413349e-07, Final residual = 6.14650463052e-09, No Iterations 1
DILUPBiCG:  Solving for NO, Initial residual = 2.22700677994e-07, Final residual = 8.62612299227e-10, No Iterations 1
DILUPBiCG:  Solving for N2O, Initial residual = 4.24517308978e-07, Final residual = 4.8870390194e-09, No Iterations 1
DILUPBiCG:  Solving for NO2, Initial residual = 1.82684519162e-07, Final residual = 1.92172834728e-09, No Iterations 1
DILUPBiCG:  Solving for HNO, Initial residual = 4.37974862209e-07, Final residual = 5.40151431483e-09, No Iterations 1
DILUPBiCG:  Solving for HON, Initial residual = 5.40042584666e-07, Final residual = 4.52474117328e-09, No Iterations 1
DILUPBiCG:  Solving for HONO, Initial residual = 3.36917876855e-07, Final residual = 3.96190659951e-10, No Iterations 1
DILUPBiCG:  Solving for H2NO, Initial residual = 6.39617586416e-07, Final residual = 7.94921382431e-09, No Iterations 1
DILUPBiCG:  Solving for HNOH, Initial residual = 6.25203867203e-07, Final residual = 6.90430572073e-09, No Iterations 1
DILUPBiCG:  Solving for NH2OH, Initial residual = 5.78656380567e-07, Final residual = 6.37365374757e-09, No Iterations 1
DILUPBiCG:  Solving for HNO2, Initial residual = 1.64689289448e-07, Final residual = 7.55639942258e-10, No Iterations 1
DILUPBiCG:  Solving for HONO2, Initial residual = 1.21758210676e-07, Final residual = 4.22854472607e-10, No Iterations 1
DILUPBiCG:  Solving for NO3, Initial residual = 2.09475568684e-07, Final residual = 1.23275666296e-09, No Iterations 1
DILUPBiCG:  Solving for HNO3, Initial residual = 1.18803884144e-07, Final residual = 3.83896522138e-10, No Iterations 1
DILUPBiCG:  Solving for h, Initial residual = 1.16872704328e-07, Final residual = 1.55840782919e-09, No Iterations 1
min/max(T) = 293.700756604, 2072.8883015
DICPCG:  Solving for p, Initial residual = 0.0012588546389, Final residual = 1.05661231838e-05, No Iterations 7
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.25667244388e-09, global = -6.53029284829e-11, cumulative = 1.28206347616e-08
DICPCG:  Solving for p, Initial residual = 4.3136600158e-05, Final residual = 9.47457376782e-07, No Iterations 5
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.16714807658e-10, global = -1.23304602901e-11, cumulative = 1.28083043013e-08
ExecutionTime = 71248.96 s  ClockTime = 72891 s


**Modifed Implementation**
min/max(T) = 293.616744295, 2073.08014324
DICPCG:  Solving for p, Initial residual = 0.00155140912379, Final residual = 1.35959403864e-05, No Iterations 7
limitPressure: max 102055.035457
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.34964097168e-09, global = -7.00153533729e-11, cumulative = -4.41615100583e-09
DICPCG:  Solving for p, Initial residual = 5.69388059289e-05, Final residual = 6.65405579502e-07, No Iterations 6
limitPressure: max 102055.862609
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 6.90487146643e-11, global = -5.21797733111e-12, cumulative = -4.42136898317e-09
ExecutionTime = 60.42 s  ClockTime = 71 s

volFieldValue volFieldValue1 write:
    volIntegrate() of N2 = 0.00870163416568
    volIntegrate() of H = 2.21434269562e-09
    volIntegrate() of H2 = 2.18984395236e-07
    volIntegrate() of O = 1.552674245e-08
    volIntegrate() of OH = 8.17774171223e-08
    volIntegrate() of H2O = 2.03290764977e-05
    volIntegrate() of HO2 = 4.43900601016e-10
    volIntegrate() of H2O2 = 3.59994430366e-10
    volIntegrate() of O2 = 0.00262155169903
    volIntegrate() of OH* = 2.1495591567e-17
    volIntegrate() of N = 1.17071706124e-10
    volIntegrate() of NH = 3.33418272604e-10
    volIntegrate() of NH2 = 2.41459069643e-09
    volIntegrate() of NH3 = 1.17017063101e-06
    volIntegrate() of NNH = 3.57208964576e-13
    volIntegrate() of N2H2 = 6.89531229391e-11
    volIntegrate() of N2H3 = 1.10111726013e-12
    volIntegrate() of N2H4 = 1.92668292281e-10
    volIntegrate() of H2NN = 3.92284594009e-13
    volIntegrate() of NO = 2.57978353833e-07
    volIntegrate() of N2O = 7.29448810425e-09
    volIntegrate() of NO2 = 1.49097569418e-08
    volIntegrate() of HNO = 2.13656694315e-10
    volIntegrate() of HON = 2.29919293561e-15
    volIntegrate() of HONO = 6.83581138758e-09
    volIntegrate() of H2NO = 4.96254403582e-10
    volIntegrate() of HNOH = 3.19129875425e-12
    volIntegrate() of NH2OH = 7.59321355867e-12
    volIntegrate() of HNO2 = 4.67136307342e-12
    volIntegrate() of HONO2 = 8.47826478668e-10
    volIntegrate() of NO3 = 1.56201777634e-12
    volIntegrate() of HNO3 = 6.99425200516e-10

Courant Number mean: 0.00293181255526 max: 0.389594899367
Time = 0.030008s

PIMPLE: Iteration 1
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
[0] Starting inflgen, time = 71 s
[0] The number of vortons is 19028
[0] Finishing inflgen, time = 71 s
 inflow generator doUpdate time = 151747
DILUPBiCG:  Solving for Ux, Initial residual = 2.16212560732e-05, Final residual = 9.30947752153e-08, No Iterations 1
DILUPBiCG:  Solving for Uy, Initial residual = 0.00170824663564, Final residual = 7.39927088221e-06, No Iterations 1
DILUPBiCG:  Solving for Uz, Initial residual = 0.00186223544977, Final residual = 7.87689121787e-06, No Iterations 1
Max/Min Unbalanced chemistry integration time: 1266077/1079566
Max/Min Unbalanced chemistry integration time in laminar model: 1290101/1116902
DILUPBiCG:  Solving for H, Initial residual = 5.11831220064e-05, Final residual = 3.72478179638e-07, No Iterations 1
DILUPBiCG:  Solving for H2, Initial residual = 8.89182028304e-06, Final residual = 8.60621683883e-08, No Iterations 1
DILUPBiCG:  Solving for O, Initial residual = 5.44729142904e-05, Final residual = 5.00185080871e-07, No Iterations 1
DILUPBiCG:  Solving for OH, Initial residual = 4.04733197937e-05, Final residual = 2.0486925632e-07, No Iterations 1
DILUPBiCG:  Solving for H2O, Initial residual = 1.28452385709e-05, Final residual = 1.08968868359e-07, No Iterations 1
DILUPBiCG:  Solving for HO2, Initial residual = 5.54794643989e-05, Final residual = 5.5971059674e-07, No Iterations 1
DILUPBiCG:  Solving for H2O2, Initial residual = 4.28505953518e-05, Final residual = 4.52928732347e-07, No Iterations 1
DILUPBiCG:  Solving for O2, Initial residual = 1.08603763597e-05, Final residual = 6.06394935932e-08, No Iterations 1
DILUPBiCG:  Solving for OH*, Initial residual = 7.27064997986e-05, Final residual = 5.56992739418e-07, No Iterations 1
DILUPBiCG:  Solving for N, Initial residual = 6.70089347704e-05, Final residual = 4.26905462264e-07, No Iterations 1
DILUPBiCG:  Solving for NH, Initial residual = 4.10120540276e-05, Final residual = 3.50590270904e-07, No Iterations 1
DILUPBiCG:  Solving for NH2, Initial residual = 3.28643498692e-05, Final residual = 2.73166727669e-07, No Iterations 1
DILUPBiCG:  Solving for NH3, Initial residual = 9.31685146899e-06, Final residual = 1.05670110392e-07, No Iterations 1
DILUPBiCG:  Solving for NNH, Initial residual = 4.35368193226e-05, Final residual = 3.8424358573e-07, No Iterations 1
DILUPBiCG:  Solving for N2H2, Initial residual = 3.57520136381e-05, Final residual = 3.20158455739e-07, No Iterations 1
DILUPBiCG:  Solving for N2H3, Initial residual = 4.00334994837e-05, Final residual = 4.55820266919e-07, No Iterations 1
DILUPBiCG:  Solving for N2H4, Initial residual = 3.098008985e-05, Final residual = 3.43327056589e-07, No Iterations 1
DILUPBiCG:  Solving for H2NN, Initial residual = 3.35466963992e-05, Final residual = 2.93958468599e-07, No Iterations 1
DILUPBiCG:  Solving for NO, Initial residual = 1.40731833333e-05, Final residual = 2.30153999813e-07, No Iterations 1
DILUPBiCG:  Solving for N2O, Initial residual = 2.58883560998e-05, Final residual = 2.22770225266e-07, No Iterations 1
DILUPBiCG:  Solving for NO2, Initial residual = 3.08654753982e-05, Final residual = 1.73466449273e-07, No Iterations 1
DILUPBiCG:  Solving for HNO, Initial residual = 3.07360984419e-05, Final residual = 2.45512959133e-07, No Iterations 1
DILUPBiCG:  Solving for HON, Initial residual = 5.04457824636e-05, Final residual = 3.36922715538e-07, No Iterations 1
DILUPBiCG:  Solving for HONO, Initial residual = 3.01961529911e-05, Final residual = 1.93373705638e-07, No Iterations 1
DILUPBiCG:  Solving for H2NO, Initial residual = 3.50006957257e-05, Final residual = 3.88369536841e-07, No Iterations 1
DILUPBiCG:  Solving for HNOH, Initial residual = 4.2416620302e-05, Final residual = 3.41729596115e-07, No Iterations 1
DILUPBiCG:  Solving for NH2OH, Initial residual = 3.31033250191e-05, Final residual = 2.61940758799e-07, No Iterations 1
DILUPBiCG:  Solving for HNO2, Initial residual = 4.35730901874e-05, Final residual = 8.01625369762e-08, No Iterations 1
DILUPBiCG:  Solving for HONO2, Initial residual = 4.44808162801e-05, Final residual = 4.39362138702e-08, No Iterations 1
DILUPBiCG:  Solving for NO3, Initial residual = 8.45623712325e-05, Final residual = 5.95161532307e-08, No Iterations 1
DILUPBiCG:  Solving for HNO3, Initial residual = 4.14471255109e-05, Final residual = 5.03564161098e-08, No Iterations 1
DILUPBiCG:  Solving for h, Initial residual = 1.28175033734e-05, Final residual = 1.11516194767e-07, No Iterations 1
min/max(T) = 293.249984841, 2073.08159632
DICPCG:  Solving for p, Initial residual = 0.0132878648442, Final residual = 6.28706703734e-05, No Iterations 6
limitPressure: max 102334.023902
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 6.48902614371e-09, global = -7.77168821534e-10, cumulative = -5.1985378047e-09
DICPCG:  Solving for p, Initial residual = 0.000182787476892, Final residual = 9.87469089434e-07, No Iterations 7
limitPressure: max 102331.961587
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 9.94460949431e-11, global = 4.51444633704e-12, cumulative = -5.19402335836e-09
PIMPLE: Iteration 2
DILUPBiCG:  Solving for Ux, Initial residual = 1.12419793892e-07, Final residual = 6.93357496678e-10, No Iterations 1
DILUPBiCG:  Solving for Uy, Initial residual = 7.24674306603e-06, Final residual = 3.06054238738e-09, No Iterations 2
DILUPBiCG:  Solving for Uz, Initial residual = 7.68832628319e-06, Final residual = 3.28591217195e-09, No Iterations 2
DILUPBiCG:  Solving for H, Initial residual = 4.52185318331e-07, Final residual = 9.10336922752e-11, No Iterations 2
DILUPBiCG:  Solving for H2, Initial residual = 1.14793538033e-07, Final residual = 1.52488199994e-09, No Iterations 1
DILUPBiCG:  Solving for O, Initial residual = 5.28606931467e-07, Final residual = 2.59436979877e-09, No Iterations 1
DILUPBiCG:  Solving for OH, Initial residual = 2.81526715113e-07, Final residual = 4.87757265017e-09, No Iterations 1
DILUPBiCG:  Solving for H2O, Initial residual = 1.26364693787e-07, Final residual = 1.81017754353e-09, No Iterations 1
DILUPBiCG:  Solving for HO2, Initial residual = 6.94257945148e-07, Final residual = 5.64213893903e-09, No Iterations 1
DILUPBiCG:  Solving for H2O2, Initial residual = 5.75555074181e-07, Final residual = 6.97993986187e-09, No Iterations 1
DILUPBiCG:  Solving for O2, Initial residual = 7.95675915958e-08, Final residual = 1.06618471338e-09, No Iterations 1
DILUPBiCG:  Solving for OH*, Initial residual = 8.18125983699e-07, Final residual = 5.42244764822e-09, No Iterations 1
DILUPBiCG:  Solving for N, Initial residual = 8.0244682725e-07, Final residual = 7.68446548798e-09, No Iterations 1
DILUPBiCG:  Solving for NH, Initial residual = 6.30095128926e-07, Final residual = 6.294919059e-09, No Iterations 1
DILUPBiCG:  Solving for NH2, Initial residual = 4.87209683875e-07, Final residual = 5.51623865673e-09, No Iterations 1
DILUPBiCG:  Solving for NH3, Initial residual = 1.54523934536e-07, Final residual = 2.01711325391e-09, No Iterations 1
DILUPBiCG:  Solving for NNH, Initial residual = 7.20360967854e-07, Final residual = 7.32347518031e-09, No Iterations 1
DILUPBiCG:  Solving for N2H2, Initial residual = 5.63499870135e-07, Final residual = 6.43349515959e-09, No Iterations 1
DILUPBiCG:  Solving for N2H3, Initial residual = 6.20105056275e-07, Final residual = 7.16613327739e-09, No Iterations 1
DILUPBiCG:  Solving for N2H4, Initial residual = 6.16370530368e-07, Final residual = 7.65187481859e-09, No Iterations 1
DILUPBiCG:  Solving for H2NN, Initial residual = 5.39277028374e-07, Final residual = 6.05711398974e-09, No Iterations 1
DILUPBiCG:  Solving for NO, Initial residual = 2.28249773031e-07, Final residual = 8.2847907267e-10, No Iterations 1
DILUPBiCG:  Solving for N2O, Initial residual = 4.25070097629e-07, Final residual = 4.91313941647e-09, No Iterations 1
DILUPBiCG:  Solving for NO2, Initial residual = 1.93387742091e-07, Final residual = 1.80943089098e-09, No Iterations 1
DILUPBiCG:  Solving for HNO, Initial residual = 4.54833484422e-07, Final residual = 5.22357167454e-09, No Iterations 1
DILUPBiCG:  Solving for HON, Initial residual = 5.62811024303e-07, Final residual = 4.52703599134e-09, No Iterations 1
DILUPBiCG:  Solving for HONO, Initial residual = 2.11087806354e-07, Final residual = 2.26683782097e-10, No Iterations 1
DILUPBiCG:  Solving for H2NO, Initial residual = 6.3627489494e-07, Final residual = 7.91800095044e-09, No Iterations 1
DILUPBiCG:  Solving for HNOH, Initial residual = 6.33828663449e-07, Final residual = 7.00835321718e-09, No Iterations 1
DILUPBiCG:  Solving for NH2OH, Initial residual = 5.00613847546e-07, Final residual = 5.81531429919e-09, No Iterations 1
DILUPBiCG:  Solving for HNO2, Initial residual = 1.78842176058e-07, Final residual = 7.91601635579e-10, No Iterations 1
DILUPBiCG:  Solving for HONO2, Initial residual = 1.38183301629e-07, Final residual = 5.9002705985e-10, No Iterations 1
DILUPBiCG:  Solving for NO3, Initial residual = 2.51097386883e-07, Final residual = 7.76168414315e-10, No Iterations 1
DILUPBiCG:  Solving for HNO3, Initial residual = 1.33336935723e-07, Final residual = 5.03656437923e-10, No Iterations 1
DILUPBiCG:  Solving for h, Initial residual = 1.2053497205e-07, Final residual = 1.58706376416e-09, No Iterations 1
min/max(T) = 293.573232375, 2073.07973392
DICPCG:  Solving for p, Initial residual = 0.00158932913293, Final residual = 1.28898399309e-05, No Iterations 7
limitPressure: max 102000.635416
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 1.26690218486e-09, global = -6.6622038674e-11, cumulative = -5.26064539704e-09
DICPCG:  Solving for p, Initial residual = 5.7737060602e-05, Final residual = 7.00594966171e-07, No Iterations 6
limitPressure: max 102000.479128
diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0
time step continuity errors : sum local = 7.17038612349e-11, global = -6.03937479529e-12, cumulative = -5.26668477183e-09
ExecutionTime = 66.9 s  ClockTime = 78 s

