/*
  目的：复现缪丹丹等（2015）表3，考察OS/PFS相关系数变化时的总体I类错误
        及两阶段OS检验P值之间的相关性。
  来源：基于生存资料探讨II/III期无缝设计靶向人群选择策略研究。

  论文明确给出的主要设置：
    第一阶段全人群样本量300；第二阶段全人群800、靶向人群400；
    第一阶段目标PFS事件数200；最终第一、二阶段OS死亡事件数250、500；
    总单侧I类错误率0.025；重复3000次；检验全人群和靶向人群两个OS假设。
  表3不考虑期中有效/无效提前终止，因此直接用两阶段OS P值做Fisher合并。

  必要的复现假设（原文没有完全报告）：
    1. 表3未列靶向比例；取50%作为基准，使第一阶段靶向样本数为150，
       第二阶段靶向样本数为400。总alpha按靶向比例分配为全人群0.0125、
       靶向人群0.0125。若更改靶向比例，还需同步修改下方target分组逻辑。
    2. 原文只称“二元指数分布”，没有给出联合分布的具体参数化。这里使用
       Marshall-Olkin共同冲击二元指数模型，且令OS/PFS边际率相同为1，
       通过lambda_common=2*rho/(1+rho)使两生存时间Pearson相关约为rho。
       该模型可生成正相关及相同指数边际；其生存时间先后不保证PFS<=OS，
       这是原文分布细节缺失下的明确建模假设。
    3. 入组时间按论文设为Uniform(0,1)。对行政试验结束时间作解析校准，
       使预期事件比例分别为200/300、250/300和500/800。原文未提供
       单位时间尺度，因此指数边际率固定为1仅用于设定相关生存时间尺度。
    4. OS检验使用有方向的Log-Rank得分统计量，直接计算“治疗降低风险”
       方向的单侧P值。最终Fisher界值由alpha2=exp(-0.5*CHISQ_4,1-alpha)
       计算。原文无早停，因此只检验两阶段OS结果；OS/PFS相关系数不会
       改变OS边际检验的理论错误率。

  结果按表3格式汇总。模拟值会受随机误差和上述未报告细节影响，不要求
  与原表每一格完全相同。
*/

options nodate nonumber;
ods listing;

/*--------------------------- 参数设置 ----------------------------*/
%let nsim         = 3000;
%let random_seed  = 846503;
%let target_share = 0.50;
%let alpha_total  = 0.025;
/* 按论文“按人群所占比例分配总alpha”的原则计算。 */
%let alpha_full   = %sysevalf(&alpha_total * (1 - &target_share));
%let alpha_target = %sysevalf(&alpha_total * &target_share);
%let n_stage1     = 300;
%let n_stage2full = 800;
%let n_stage2targ = 400;

/* 让边际指数生存时间均值为1，并得到目标Pearson相关系数rho。 */
%let rho_list = 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9;

/* 表3原文数值：总体I类错误、两阶段全人群P值相关、两阶段靶向人群P值相关。 */
data table3_reference;
    input rho reference_fwer reference_corr_full reference_corr_target;
    datalines;
0.1 0.019 -0.018  0.006
0.2 0.022  0.009  0.012
0.3 0.021  0.009  0.013
0.4 0.022  0.007  0.015
0.5 0.022 -0.018  0.020
0.6 0.022  0.003  0.008
0.7 0.019 -0.013 -0.012
0.8 0.020  0.018 -0.019
0.9 0.021  0.004 -0.022
;
run;

data table3_simulation;
    length rho simulations fwer_sim type1_full_sim type1_target_sim
           corr_full_sim corr_target_sim 8;
    stop;
run;

%macro simulate_rho(rho=, rho_index=);

    /*
      生成每次试验两个阶段的相关OS/PFS生存数据。
      stage=1：300例，150例靶向、150例非靶向；
      stage=2：800例，400例靶向、400例非靶向。
      同一批受试者同时用于全人群和靶向人群分析，因而两种人群的检验
      统计量相关；两个阶段使用独立受试者。
    */
    data _simdata;
        length analysis_pop $1;
        call streaminit(&random_seed + 1009*&rho_index);

        lambda_common = 2*&rho / (1 + &rho);
        lambda_specific = (1 - &rho) / (1 + &rho);

        /* Uniform(0,1)入组下的行政结束时间，用于校准预期事件比例。 */
        tau_pfs_stage1 = -log(1 - 200/&n_stage1) + log(exp(1) - 1);
        tau_os_stage1  = -log(1 - 250/&n_stage1) + log(exp(1) - 1);
        tau_stage2     = -log(1 - 500/&n_stage2full) + log(exp(1) - 1);

        do sim = 1 to &nsim;
            do stage = 1 to 2;
                if stage = 1 then n_subject = &n_stage1;
                else n_subject = &n_stage2full;

                do subject = 1 to n_subject;
                    /*
                      每四人一组：两人靶向、两人非靶向；每个亚组内治疗/
                      对照各半，保证设计比例精确而非仅在期望上相等。
                    */
                    target = (mod(subject - 1, 4) < 2);
                    arm = mod(subject - 1, 2);

                    entry_time = rand("UNIFORM");
                    common_time = rand("EXPONENTIAL") / lambda_common;
                    os_idio_time = rand("EXPONENTIAL") / lambda_specific;
                    pfs_idio_time = rand("EXPONENTIAL") / lambda_specific;
                    os_true = min(common_time, os_idio_time);
                    pfs_true = min(common_time, pfs_idio_time);

                    if stage = 1 then do;
                        os_followup = max(0, tau_os_stage1 - entry_time);
                        pfs_followup = max(0, tau_pfs_stage1 - entry_time);
                    end;
                    else do;
                        os_followup = max(0, tau_stage2 - entry_time);
                        pfs_followup = max(0, tau_stage2 - entry_time);
                    end;

                    os_time = min(os_true, os_followup);
                    os_event = (os_true <= os_followup);
                    pfs_time = min(pfs_true, pfs_followup);
                    pfs_event = (pfs_true <= pfs_followup);
                    rho = &rho;

                    /* 全人群分析集。 */
                    analysis_pop = "F";
                    output;

                    /* 靶向人群是全人群的预先定义子集。 */
                    if target = 1 then do;
                        analysis_pop = "T";
                        output;
                    end;
                end;
            end;
        end;

        keep rho sim stage subject analysis_pop arm target entry_time
             os_time os_event pfs_time pfs_event;
    run;

    /*
      直接计算有方向的Log-Rank得分统计量，避免把一个检验的双侧P值
      与另一个模型（Cox回归）的方向符号拼接。

      时间按降序处理：逐行加入风险集。连续指数分布几乎必然无并列死亡
      时间，因此每个死亡时点 d=1，风险集内治疗组比例为 n1/n。
      若存在并列事件，该简化计算需改为按并列时点分组并使用并列校正。
    */
    proc sort data=_simdata;
        by rho stage analysis_pop sim descending os_time;
    run;

    data _stage_p;
        set _simdata;
        by rho stage analysis_pop sim descending os_time;
        retain n_risk n_risk1 observed expected variance;

        if first.sim then do;
            n_risk = 0;
            n_risk1 = 0;
            observed = 0;
            expected = 0;
            variance = 0;
        end;

        n_risk + 1;
        if arm = 1 then n_risk1 + 1;

        if os_event = 1 then do;
            risk_fraction = n_risk1 / n_risk;
            observed + arm;
            expected + risk_fraction;
            variance + risk_fraction * (1 - risk_fraction);
        end;

        if last.sim then do;
            if variance > 0 then do;
                logrank_z = (observed - expected) / sqrt(variance);
                /* arm=1是试验组；负向Z代表试验组死亡较少。 */
                p_one_sided = probnorm(logrank_z);
            end;
            else do;
                put "ERROR: Log-Rank variance is zero for " rho= stage=
                    analysis_pop= sim=;
                abort cancel;
            end;
            output;
        end;

        keep rho stage analysis_pop sim logrank_z p_one_sided;
    run;

    /* 将两个阶段及两个人群的单侧P值放入同一行。 */
    proc sql;
        create table _wide as
        select sim,
               max(case when analysis_pop="F" and stage=1
                        then p_one_sided else . end) as p1_full,
               max(case when analysis_pop="F" and stage=2
                        then p_one_sided else . end) as p2_full,
               max(case when analysis_pop="T" and stage=1
                        then p_one_sided else . end) as p1_target,
               max(case when analysis_pop="T" and stage=2
                        then p_one_sided else . end) as p2_target
        from _stage_p
        group by sim;
    quit;

    /*
      Fisher合并：C=p1*p2。对各人群分配的单侧alpha计算最终阈值；
      至少拒绝全人群或靶向人群一个原假设，即记为总体I类错误。
    */
    data _wide;
        set _wide;
        alpha2_full = exp(
            -0.5 * quantile("CHISQUARE", 1 - &alpha_full, 4)
        );
        alpha2_target = exp(
            -0.5 * quantile("CHISQUARE", 1 - &alpha_target, 4)
        );

        reject_full = (p1_full * p2_full <= alpha2_full);
        reject_target = (p1_target * p2_target <= alpha2_target);
        reject_any = max(reject_full, reject_target);
    run;

    /* 汇总总体错误率和两阶段P值相关系数。 */
    proc sql;
        create table _summary_base as
        select &rho as rho,
               count(*) as simulations,
               mean(reject_any) as fwer_sim,
               mean(reject_full) as type1_full_sim,
               mean(reject_target) as type1_target_sim
        from _wide;
    quit;

    proc corr data=_wide noprint outp=_corr_matrix;
        var p1_full p2_full p1_target p2_target;
    run;

    data _corr_summary;
        set _corr_matrix end=last;
        retain corr_full_sim corr_target_sim;
        if _TYPE_ = "CORR" and _NAME_ = "p1_full" then
            corr_full_sim = p2_full;
        if _TYPE_ = "CORR" and _NAME_ = "p1_target" then
            corr_target_sim = p2_target;
        if last then output;
        keep corr_full_sim corr_target_sim;
    run;

    data _summary;
        merge _summary_base _corr_summary;
        rho = &rho;
    run;

    proc append base=table3_simulation data=_summary force;
    run;

    /* 清除当前相关系数的中间数据，避免多情景模拟累积占用空间。 */
    proc datasets library=work nolist nowarn;
        delete _simdata _stage_p _wide _summary_base _corr_matrix
               _corr_summary _summary;
    quit;
%mend;

%macro run_all_correlations;
    %do rho_index = 1 %to 9;
        %let rho = %scan(&rho_list, &rho_index, %str( ));
        %simulate_rho(rho=&rho, rho_index=&rho_index);
    %end;
%mend;
%run_all_correlations;

/* 与论文表3逐行并列，显示Monte Carlo估计及原文报告值。 */
proc sql;
    create table table3_comparison as
    select s.rho,
           s.simulations,
           s.fwer_sim,
           r.reference_fwer,
           s.corr_full_sim,
           r.reference_corr_full,
           s.corr_target_sim,
           r.reference_corr_target,
           s.type1_full_sim,
           s.type1_target_sim
    from table3_simulation as s
    left join table3_reference as r
        on s.rho = r.rho
    order by s.rho;
quit;

title "表3复现：OS与PFS相关下的总体I类错误及阶段P值相关";
proc print data=table3_comparison noobs label;
    var rho simulations fwer_sim reference_fwer
        corr_full_sim reference_corr_full
        corr_target_sim reference_corr_target
        type1_full_sim type1_target_sim;
    label rho="OS/PFS相关系数"
          simulations="模拟次数"
          fwer_sim="模拟总体I类错误"
          reference_fwer="表3总体I类错误"
          corr_full_sim="模拟全人群p1/p2相关"
          reference_corr_full="表3全人群p1/p2相关"
          corr_target_sim="模拟靶向人群p1/p2相关"
          reference_corr_target="表3靶向人群p1/p2相关"
          type1_full_sim="全人群边际拒绝率"
          type1_target_sim="靶向人群边际拒绝率";
    format rho 5.1 fwer_sim reference_fwer
           corr_full_sim reference_corr_full
           corr_target_sim reference_corr_target
           type1_full_sim type1_target_sim 8.4;
run;
title;
