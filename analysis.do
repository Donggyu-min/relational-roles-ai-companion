/*==============================================================================
  Relational roles in human-AI companionship and mental well-being
  Analysis code (Stata 14.1)

  Data files (not publicly available; see Data availability statement):
    survey_data.dta       user-week panel of weekly surveys (one row per user per
                          survey opportunity until the user stops responding)
    conversation_data.dta user-conversation data
    imputed_data.dta      user-week panel with imputed post-dropout outcomes

  Condition indicators (renamed by the program -make_conditions- below so
  that they match the manuscript):
    C  = control (casual conversation; reference category)
    T1 = attachment
    T2 = caregiving
    T3 = affiliation
==============================================================================*/

version 14.1
clear all
set more off

* Create condition indicators matching the manuscript
*   C  = control (casual conversation; reference category)
*   T1 = attachment
*   T2 = caregiving
*   T3 = affiliation
* In the original data files, T1 = control, T2 = caregiving, T3 = attachment
* and T4 = affiliation; they are renamed here.
capture program drop make_conditions
program define make_conditions
    capture drop T?X*
    rename T1 C
    rename T3 T1
    rename T4 T3
    capture drop condition
    gen condition = 1*C + 2*T1 + 3*T2 + 4*T3
    label define condlbl 1 "C: Control" 2 "T1: Attachment" 3 "T2: Caregiving" 4 "T3: Affiliation", replace
    label values condition condlbl
    capture confirm variable isolation
    if !_rc {
        gen T1Xisolation = T1 * isolation
        gen T2Xisolation = T2 * isolation
        gen T3Xisolation = T3 * isolation
    }
end


/*==============================================================================
  1. Randomization check (Supplementary Table 3)
==============================================================================*/

use "survey_data.dta", clear
make_conditions

* One row per randomized user (enrolment wave)
preserve
keep if stage == 1

foreach v of varlist age_w male isolation init_merged_score_inverse        ///
        init_sadness init_loneliness init_depression init_self_esteem      ///
        init_self_pos init_future_pos pre_message_cnt                      ///
        pre_message_length_avg pre_pos_avg pre_neg_avg {
    display _n "----- `v' -----"
    tabstat `v', by(condition) statistics(mean sd n) nototal
    oneway `v' condition
}
restore


/*==============================================================================
  2. Conversation outcomes (Fig. 3, Supplementary Table 1)
     Poisson regressions at the user-conversation level, with the number of
     messages in the conversation as the exposure; incidence rate ratios.
     The prompt and the user's immediate reply are excluded from the counts.
==============================================================================*/

use "conversation_data.dta", clear
make_conditions

* NOTE: replace the outcome, exposure and covariate names below with the
* variable names used in conversation_data.dta.
global conv_controls age_w i.gender_n i.job_n tenure pre_message_cnt_ln

foreach y in ai_support user_support shared_activity ///
             confiding confidence enjoyment {
    poisson `y' T1 T2 T3 isolation pre_`y' $conv_controls, ///
        exposure(message_cnt) irr vce(cluster user_id)
    estimates store conv_`y'
}
estimates table conv_*, keep(T1 T2 T3 isolation) eform b(%9.3f) se(%9.3f) p(%9.3f) stats(N r2_p)


/*==============================================================================
  3. Effects on mental well-being (Table 2)
     Outcome: change in the composite mental well-being score from week t-1
     to week t. OLS, Heckman two-step and IPCW (logit, Weibull AFT, Cox).
==============================================================================*/

use "survey_data.dta", clear
make_conditions
xtset user_id_n stage

global dv       dv_merged_score_inv_diff
global controls isolation age_w i.gender_n pre_message_cnt_ln stage_conversation_cnt_ln i.stage i.week_n

* ---- 3a. OLS -----------------------------------------------------------------
regress $dv T1 T2 T3 $controls, vce(cluster user_id_n)
estimates store main_ols

* ---- 3b. Heckman two-step (selection: weekend survey notification) ----------
heckman $dv T1 T2 T3 $controls, select(weekend_join $controls) twostep
estimates store main_heck

* ---- 3c. Covariates for the attrition (censoring) models --------------------
*      Lagged conversational features from the previous stage; for the first
*      stage, the corresponding pre-treatment values are used.
capture confirm variable stage_conversation_cnt
if _rc gen stage_conversation_cnt = exp(stage_conversation_cnt_ln)

foreach e in happiness fun thanks relaxed confidence sadness anger anxiety hurt {
    gen stage_`e'_avg = stage_`e'_sum / (stage_conversation_cnt + 1)
    gen prior_`e'_avg = L.stage_`e'_avg
    replace prior_`e'_avg = pre_`e'_avg if stage == 1
}
gen prior_conv_cnt_ln = L.stage_conversation_cnt_ln
replace prior_conv_cnt_ln = pre_message_cnt_ln if stage == 1
gen prior_conv_avg = L.stage_conversation_avg
replace prior_conv_avg = pre_message_cnt_ln if stage == 1

global covariate isolation age_w i.gender_n prior_conv_cnt_ln prior_conv_avg      ///
                 prior_happiness_avg prior_fun_avg prior_thanks_avg            ///
                 prior_relaxed_avg prior_confidence_avg prior_sadness_avg      ///
                 prior_anger_avg prior_anxiety_avg prior_hurt_avg

* Program to trim weights at the 1st and 99th percentiles
capture program drop trimw
program define trimw
    _pctile `1', percentiles(1 99)
    replace `1' = r(r1) if `1' < r(r1) & !missing(`1')
    replace `1' = r(r2) if `1' > r(r2) & !missing(`1')
end

* ---- 3d. IPCW weights: logistic regression ----------------------------------
logit survey_join T1 T2 T3 i.stage $covariate
predict p_logit, pr
gen w_logit = survey_join/p_logit + (1 - survey_join)/(1 - p_logit)
trimw w_logit

* ---- 3e. IPCW weights: Weibull accelerated failure time ---------------------
stset stage, id(user_id_n) failure(survey_dropped)
streg T1 T2 T3 $covariate, distribution(weibull)
predict s_aft, surv
gen w_aft = survey_join/s_aft + (1 - survey_join)/(1 - s_aft)
trimw w_aft

* ---- 3f. IPCW weights: Cox proportional hazards -----------------------------
stcox T1 T2 T3 $covariate
predict xb_cox, xb
predict h0_cox, basechazard
gen s_cox = exp(-h0_cox * exp(xb_cox))
gen w_cox = survey_join/s_cox + (1 - survey_join)/(1 - s_cox)
trimw w_cox
stset, clear

* ---- 3g. IPCW-weighted OLS ---------------------------------------------------
foreach w in logit aft cox {
    regress $dv T1 T2 T3 $controls [pw = w_`w'], vce(cluster user_id_n)
    estimates store main_`w'
}

estimates table main_ols main_heck main_logit main_aft main_cox, ///
    keep(T1 T2 T3 isolation pre_message_cnt_ln stage_conversation_cnt_ln) ///
    b(%9.3f) se(%9.3f) p(%9.3f) stats(N r2)


/*==============================================================================
  4. Heterogeneity by social isolation (Table 3)
==============================================================================*/

global hte T1 T2 T3 T1Xisolation T2Xisolation T3Xisolation

regress $dv $hte $controls, vce(cluster user_id_n)
estimates store hte_ols
heckman $dv $hte $controls, select(weekend_join $controls) twostep
estimates store hte_heck
foreach w in logit aft cox {
    regress $dv $hte $controls [pw = w_`w'], vce(cluster user_id_n)
    estimates store hte_`w'
}

estimates table hte_ols hte_heck hte_logit hte_aft hte_cox, ///
    keep($hte isolation age_w pre_message_cnt_ln stage_conversation_cnt_ln) ///
    b(%9.3f) se(%9.3f) p(%9.3f) stats(N r2)

* Number of socially isolated users and user-weeks in the analytic sample
count if isolation == 1 & !missing($dv)
preserve
keep if isolation == 1 & !missing($dv)
duplicates drop user_id_n, force
count
restore


/*==============================================================================
  5. Additional statistics reported in the text
==============================================================================*/

* ---- 5a. Holm correction across the three treatment contrasts (OLS) --------
estimates restore main_ols
local df = e(N_clust) - 1
foreach t in T1 T2 T3 {
    local p_`t' = 2 * ttail(`df', abs(_b[`t'] / _se[`t']))
    display "`t': b = " %6.3f _b[`t'] "  t(" `df' ") = " %5.2f _b[`t']/_se[`t'] "  P = " %6.4f `p_`t''
}
* Holm: multiply the smallest P by 3, the next by 2 and the largest by 1
* (with monotonicity enforced); applied to the P values displayed above.

* ---- 5b. Equivalence tests (TOST), smallest effect size of interest --------
*      0.1 standard deviations of the outcome
quietly summarize $dv
local sesoi = 0.1 * r(sd)
display "SESOI (points) = " %6.3f `sesoi'
estimates restore main_ols
foreach t in T1 T3 {
    local t_low = (_b[`t'] + `sesoi') / _se[`t']
    local t_upp = (_b[`t'] - `sesoi') / _se[`t']
    display "`t': lower P = " %6.4f ttail(`df', `t_low') ///
            "  upper P = " %6.4f (1 - ttail(`df', `t_upp'))
}

* ---- 5c. Sensitivity power analysis ------------------------------------------
*      Minimum detectable effect (80% power, two-sided alpha = 0.05)
estimates restore main_ols
local mde = (invttail(`df', 0.025) + invnormal(0.80)) * _se[T2]
quietly summarize $dv
display "MDE = " %6.3f `mde' " points (" %4.2f `mde'/r(sd) " s.d.)"

* ---- 5d. Internal consistency of the mental well-being composite -----------
alpha dv_sadness_inv dv_loneliness_inv dv_depression_inv ///
      dv_self_esteem dv_future_pos dv_self_pos if !missing($dv)

* ---- 5e. Survey completion by condition (Supplementary Fig. 1) -------------
*      Weekly survey wave from days since enrolment (surveys on days 7, 14,
*      21 and 28; users could skip a survey and complete later ones).
gen days_since_join = (datetime_survey - join_date) / (1000*60*60*24)
gen survey_wave = floor(days_since_join / 7) if survey_join == 1
replace survey_wave = 1 if survey_wave < 1 & survey_join == 1
replace survey_wave = 4 if survey_wave > 4 & survey_join == 1
tabulate condition survey_wave if survey_join == 1

preserve
bysort user_id_n: egen any_survey = max(survey_join)
duplicates drop user_id_n, force
tabulate condition any_survey, chi2 row
restore


/*==============================================================================
  6. Sensitivity to imputation of post-dropout outcomes (Supplementary Table 2)
==============================================================================*/

use "imputed_data.dta", clear
make_conditions

global controls_imp isolation age_w pre_message_cnt_ln stage_conversation_cnt_ln i.gender_n i.stage i.abs_week

* Scenarios: last observed value, survey-wave value, and fixed changes of
* -1, -0.5, 0, +0.5 and +1 from the dropout week onward
local i = 1
foreach y in dv_merged_score_LOCF dv_merged_score_stage dv_merged_score_neg1_sus ///
             dv_merged_score_neg05_sus dv_merged_score_0_sus                  ///
             dv_merged_score_05_sus dv_merged_score_1_sus {
    regress `y' T1 T2 T3 $controls_imp if sample == 1 & stage > 0, vce(cluster user_id)
    estimates store imp_`i'
    local ++i
}
estimates table imp_*, keep(T1 T2 T3) b(%9.3f) se(%9.3f) p(%9.3f) stats(N r2)
