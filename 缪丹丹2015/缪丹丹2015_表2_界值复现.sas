/*1234
  目的：复现缪丹丹等（2015）表2“靶向占不同比例期中分析与最终分析界值”。
  来源：基于生存资料探讨II/III期无缝设计靶向人群选择策略研究。

  本表是解析计算，不需要生成dummy survival data或运行PROC LIFETEST：
  期中有效界值采用 alpha1 = alpha * t；
  最终Fisher合并界值采用 alpha2 = exp(-0.5 * chi-square quantile)，df=4；
  期中无效界值采用 beta = exp(log(alpha1) + (alpha-alpha1)/alpha2)。

  论文提供了各人群分配的alpha及期中有效界值，但没有逐行列出信息时间t；
  因而t由表2的alpha1/alpha反算，用于展示和核对alpha1计算。
  文中称总I类错误率0.025。按表2录入的全人群和靶向人群alpha分配，
  每个靶向比例下两者之和均为0.025。
  期中PFS事件数200、最终死亡事件数第一阶段250和第二阶段500、模拟3000次
  是论文模拟设置，不直接参与表2这组界值的解析计算。

  注意：程序同时打印公式计算值和论文表2原值，便于核对原文四舍五入/
  录入差异；不要将论文原值和程序计算值静默混为一谈。
  按公式核对时，表2中0.2靶向人群的最终界值0.0060与alpha2公式不符
  （公式给出约0.0006，且该值可复现其无效界值0.3000）；0.8全人群最终
  界值公式四舍五入为0.0023而表中为0.0022；0.8靶向人群无效界值0.5900
  也不能由表中alpha、alpha1及alpha2按公式得到。程序保留这些原文值供对照。
*/

options nodate nonumber;
ods listing;

/*--------------------- 论文表2输入数据 ---------------------------*/
data table2_input;
    length population $12;
    input target_share population $
          alpha_alloc alpha1_paper beta_paper alpha2_paper;

    /* 信息时间未在表2逐项给出，按公式alpha1=alpha*t反算。 */
    information_time = alpha1_paper / alpha_alloc;
    alpha1_calculated = alpha_alloc * information_time;

    /* Fisher合并法：-2*log(p1*p2)服从自由度为4的卡方分布。 */
    alpha2_exact = exp(
        -0.5 * quantile("CHISQUARE", 1 - alpha_alloc, 4)
    );
    alpha2_calculated = round(alpha2_exact, 0.0001);

    /* 按未舍入的Fisher阈值计算无效终止界值。 */
    beta_exact = exp(
        log(alpha1_calculated)
        + (alpha_alloc - alpha1_calculated) / alpha2_exact
    );

    /* 用四位小数最终界值代入公式，便于与表2刊出的beta比较。 */
    beta_using_calculated_alpha2 = exp(
        log(alpha1_calculated)
        + (alpha_alloc - alpha1_calculated) / alpha2_calculated
    );

    /* 另用论文刊出的最终界值代入，帮助识别原表可能的录入差异。 */
    beta_using_paper_alpha2 = exp(
        log(alpha1_calculated)
        + (alpha_alloc - alpha1_calculated) / alpha2_paper
    );

    datalines;
0.2 全人群 0.0200 0.0070 0.6200 0.0029
0.2 靶向人群 0.0050 0.0020 0.3000 0.0060
0.4 全人群 0.0180 0.0060 0.6000 0.0026
0.4 靶向人群 0.0070 0.0023 0.4300 0.0009
0.6 全人群 0.0140 0.0047 0.6300 0.0019
0.6 靶向人群 0.0110 0.0037 0.4800 0.0015
0.8 全人群 0.0160 0.0052 0.5900 0.0022
0.8 靶向人群 0.0090 0.0031 0.5900 0.0012
;
run;

/* 核对每个靶向比例下分配给两个人群的alpha之和是否为0.025。 */
proc sql;
    create table alpha_allocation_check as
    select target_share,
           sum(alpha_alloc) as alpha_sum format=8.4
    from table2_input
    group by target_share
    order by target_share;
quit;

title "表2复现：总I类错误分配检查";
proc print data=alpha_allocation_check noobs label;
    label target_share="靶向人群比例"
          alpha_sum="全人群+靶向人群alpha";
    format target_share 8.1 alpha_sum 8.4;
run;

title "表2复现：期中及最终分析界值（公式值与论文值对照）";
proc print data=table2_input noobs label;
    var target_share population alpha_alloc information_time
        alpha1_calculated alpha1_paper
        beta_exact beta_using_calculated_alpha2 beta_paper
        beta_using_paper_alpha2
        alpha2_exact alpha2_calculated alpha2_paper;
    label target_share="靶向比例"
          population="分析人群"
          alpha_alloc="分配总I类错误"
          information_time="反算信息时间t"
          alpha1_calculated="公式期中有效界值"
          alpha1_paper="表2期中有效界值"
          beta_exact="公式无效界值(精确alpha2)"
          beta_using_calculated_alpha2="公式无效界值(用计算alpha2四位值)"
          beta_paper="表2无效界值"
          beta_using_paper_alpha2="公式无效界值(用表2 alpha2)"
          alpha2_exact="Fisher最终界值(未舍入)"
          alpha2_calculated="Fisher最终界值(4位)"
          alpha2_paper="表2最终界值";
    format target_share 8.1 alpha_alloc 8.4 information_time 8.4
           alpha1_calculated alpha1_paper beta_exact
           beta_using_calculated_alpha2 beta_paper
           beta_using_paper_alpha2
           alpha2_exact alpha2_calculated alpha2_paper 8.4;
run;
title;
