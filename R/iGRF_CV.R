library(tidyverse)

#' iGRFCV
#'
#' function to run Cross-Validation on whole dataset (except for external validation set) to get final subgroup decision G_iCF
#' @param dat dataset for overall population
#' @param K cross-validation fold
#' @param treeNo tree No
#' @param iterationNo iteration No (if = 1 then oneCF)
#' @param min.split.var minimum number of variables to split population
#' @param split_val_round_posi split value rounding position
#' @param P_threshold threshold for P value
#' @param variable_type high-dimensional (HD) or non-HD
#' @param hdPctTop if high-dimensional (HD) variable, the top percentile used to split population
#' @param HTE_P_cf.raw P-value for HTE test in raw CF
#' @param variable_type high-dimensional (HD) or non-HD
#' @param hdPctTop if high-dimensional (HD) variable, the top percentile used to split population
#' @param horizon time horizon for survival outcome
#' @param vars_forest variables used to build forest
#' @param denominator denominator used to set
#'   min.node.size = round(nrow(dat)/denominator) for D2-D5
#' @param foresttype type of forest, e.g. "causal", "causal-survival"
#'
#' @return final subgroup decision G_iCF
#'
#' @export

iGRFCV <- function(dat, 
                   K, 
                   treeNo, 
                   iterationNo, 
                   min.split.var, 
                   split_val_round_posi,
                   variable_type, 
                   hdPctTop, 
                   time,
                   event,
                   treatment,
                   horizon,
                   vars_forest,
                   foresttype) {
  
  s_iGRF_CV <- Sys.time()
  intTRUE <<- "Unknown"
  truth.list <<- TRUTH(intTRUE)
  
  model.g2.act <- list()
  model.g3.act <- list()
  model.g4.act <- list()
  model.g5.act <- list()

  model.g2.tran <- list()
  model.g3.tran <- list()
  model.g4.tran <- list()
  model.g5.tran <- list()
  model.m.tran <- list()

  f_raw_key <- list()
  PS_distribution <- list()
  iptw_u <- list()
  iptw_u_summary <- list()
  IPTW_distribution <- list()
  Y_star.L <- list()
  Y_star_summary <- list()
  Y_star_distribution <- list()

  Y_star_No0 <- list()
  Y_star_No0_summary <- list()
  Y_star_No0_distribution <- list()

  W.hat_test <- list()
  PS_distribution_test <- list()
  iptw_u_test <- list()
  iptw_u_summary_test <- list()
  IPTW_distribution_test <- list()
  Y_star_test.L <- list()
  Y_star_summary_test <- list()
  Y_star_distribution_test <- list()

  Y_star_No0_test <- list()
  Y_star_No0_summary_test <- list()
  Y_star_No0_distribution_test <- list()

  W.hat_train <- list()
  Y.hat_train <- list()
  W.hat_test <- list()
  Y_train <- list()
  Y_test <- list()
  yT_train <- list()
  yT_test <- list()

  mse_per_fold.g2.act <- list()
  mse_per_fold.g3.act <- list()
  mse_per_fold.g4.act <- list()
  mse_per_fold.g5.act <- list()
  mse_per_fold.m.act <- list()
  mse_per_fold.g2.tran <- list()
  mse_per_fold.g3.tran <- list()
  mse_per_fold.g4.tran <- list()
  mse_per_fold.g5.tran <- list()
  mse_per_fold.m.tran <- list()

  SG_D <- list()
  vote_D5_tree.syn <- list()
  vote_D4_tree.syn <- list()
  vote_D3_tree.syn <- list()
  vote_D2_tree.syn <- list()

  vote_D5_subgroup.L <- list()
  vote_D4_subgroup.L <- list()
  vote_D3_subgroup.L <- list()
  vote_D2_subgroup.L <- list()

  stability_D5_T_r <- list()
  stability_D4_T_r <- list()
  stability_D3_T_r <- list()
  stability_D2_T_r <- list()

  Deci_Final_iGRF.tran.tr <- list()

  test_data.tran <- list()

  Test_ID_SG_iGRF <- list()

  selected_f.idx.L <- list()
  accuracy_per_fold <- list()

  if (foresttype=="causal-survival") {
    D <- dat$D
    Y <- dat$Y # Y represents time
  } else if (foresttype=="causal") {
    D <- dat$D
    Y <- dat$Y # Y represents outcome
  }
  
  X <- dat[, vars_forest, drop = FALSE] #features
  W <- dat$W #treatment
  
  set.seed(1234)
  tt_indicies <- caret::createFolds(y = dat[, 1], k = K)

  for (f in 1:length(tt_indicies)) {
    Train_f <- dat[-tt_indicies[[f]], , drop = FALSE]
    Test_f <- dat[tt_indicies[[f]], , drop = FALSE]

    ID_f <- 1:nrow(dat)
   Train_ID_f <- Train_f
   Train_ID_f$ID <- ID_f[-tt_indicies[[f]]]
   Test_ID_f <- Test_f
   Test_ID_f$ID <- tt_indicies[[f]]
   
    # ============================== raw full CSF for CV training data ==============================
    # for each training set, X, Y, W ... are regenerated

    # select S key variables in tran set
    f_raw_key[[f]] <- GRF_RAW_key(Train_f, min.split.var, variable_type, hdPctTop, foresttype)
    selected_f.idx.L[[f]] <- f_raw_key[[f]]$selected_f.idx
    
    # unstablized IPTW for calculation of transformed outcome
    #------------------------------------------ train set----------------------------------------------------------------
    W.hat_train[[f]] <- f_raw_key[[f]]$W.hat
    PS_distribution[[f]] <- GG_PS(Train_f, W.hat_train[[f]], "Propensity Score", "PS_trainCV")

    iptw_u[[f]] <- ifelse(f_raw_key[[f]]$W == 1, 1 / W.hat_train[[f]], 1 / (1 - W.hat_train[[f]]))
    iptw_u_summary[[f]] <- summary(iptw_u[[f]])
    IPTW_distribution[[f]] <- GG_PS(Train_f, iptw_u[[f]], "Inverse Probabilty Treatment Weight", "iptw_trainCV")

    #-------------------------------------------test set----------------------------------------------------------------
    W.hat_test[[f]] <- regression_forest_4PS(Test_ID_f)
    PS_distribution_test[[f]] <- GG_PS(Test_f, W.hat_test[[f]], "Propensity Score", "PS_testCV")
    iptw_u_test[[f]] <- ifelse(Test_f$W == 1, 1 / W.hat_test[[f]], 1 / (1 - W.hat_test[[f]]))
    iptw_u_summary_test[[f]] <- summary(iptw_u_test[[f]])
    IPTW_distribution_test[[f]] <- GG_PS(Test_f, iptw_u_test[[f]], "Inverse Probabilty Treatment Weight", "iptw_testCV")

    # calculation of y(T) = T for CF and y(T) = \mu for CSF
    if (foresttype == "causal") {
      Y.hat_train[[f]] <- f_raw_key[[f]]$Y.hat
      Y_train[[f]] <- f_raw_key[[f]]$Y
      Y_test[[f]] <- Test_f$Y
      yT_train[[f]] <- "NA"
      yT_test[[f]] <- "NA"
    } else if (foresttype == "causal-survival") {
      # training set
      Y.grid_tr <- sort(unique(f_raw_key[[f]]$Y))
      # Fit P[T_i > t | X_i].
      sf.survival_tr <- grf::survival_forest(f_raw_key[[f]]$X, f_raw_key[[f]]$Y, f_raw_key[[f]]$D1, failure.times = Y.grid_tr, num.trees = 500, prediction.type = "Nelson-Aalen")
      S.hat_tr <- predict(sf.survival_tr)$predictions
      # Fit P[C_i > t | X_i].
      sf.censor_tr <- grf::survival_forest(f_raw_key[[f]]$X, f_raw_key[[f]]$Y, 1 - f_raw_key[[f]]$D1, failure.times = Y.grid_tr, num.trees = 500, prediction.type = "Nelson-Aalen")
      C.hat_tr <- predict(sf.censor_tr)$predictions
      #----------------------------------------------------------------
      mu.hat_tr <- get_survival_scores(f_raw_key[[f]]$Y, f_raw_key[[f]]$D1, horizon, S.hat_tr, C.hat_tr, Y.grid_tr, target = "survival.probability")
      mean(mu.hat_tr$mu.star)

      # test set
      Y.grid_te <- sort(unique(Test_f$Y))
      # Fit P[T_i > t | X_i].
      sf.survival_te <- grf::survival_forest(Test_f %>% select(-c(W, Y, D)), Test_f$Y, Test_f$D, failure.times = Y.grid_te, num.trees = 500, prediction.type = "Nelson-Aalen")
      S.hat_te <- predict(sf.survival_te)$predictions
      # Fit P[C_i > t | X_i].
      sf.censor_te <- grf::survival_forest(Test_f %>% select(-c(W, Y, D)), Test_f$Y, 1 - Test_f$D, failure.times = Y.grid_te, num.trees = 500, prediction.type = "Nelson-Aalen")
      C.hat_te <- predict(sf.censor_te)$predictions
      #----------------------------------------------------------------
      mu.hat_te <- get_survival_scores(Test_f$Y, Test_f$D, horizon, S.hat_te, C.hat_te, Y.grid_te, target = "survival.probability")
      mean(mu.hat_te$mu.star)

      yT_train[[f]] <- mu.hat_tr$mu.star
      summary(yT_train[[f]])
      yT_test[[f]] <- mu.hat_te$mu.star
      summary(yT_test[[f]])
    }

    # transformed outcome: Y_star = y(T) * {W/e + (1-W)/(1-e)}
    if (foresttype == "causal") {
      Y_star.L[[f]] <- ifelse(Train_f$W == 1, Y_train[[f]] / W.hat_train[[f]], -Y_train[[f]] / (1 - W.hat_train[[f]]))
      Y_star_test.L[[f]] <- ifelse(Test_f$W == 1, Y_test[[f]] / W.hat_test[[f]], -Y_test[[f]] / (1 - W.hat_test[[f]]))
    } else if (foresttype == "causal-survival") {
      # non-zero Y_star doesn't exist for CSF, as predicted y(Ti) will not be exactly 0, i.e. all y(Ti) are non-zero
      Y_star.L[[f]] <- ifelse(Train_f$W == 1, yT_train[[f]] / W.hat_train[[f]], -yT_train[[f]] / (1 - W.hat_train[[f]]))
      Y_star_test.L[[f]] <- ifelse(Test_f$W == 1, yT_test[[f]] / W.hat_test[[f]], -yT_test[[f]] / (1 - W.hat_test[[f]]))
    }

    # non-zero transformed outcome
    Y_star_No0[[f]] <- Y_star.L[[f]][Y_star.L[[f]] != 0]
    Y_star_No0_summary[[f]] <- summary(Y_star_No0[[f]])
    Y_star_No0_test[[f]] <- Y_star_test.L[[f]][Y_star_test.L[[f]] != 0]
    Y_star_No0_summary_test[[f]] <- summary(Y_star_No0_test[[f]])
    
    if (foresttype == "causal") {
      Y_star_No0_distribution[[f]] <- GG_Y_star(Train_f, Y_star_No0[[f]], TRUE)
      Y_star_No0_distribution_test[[f]] <- GG_Y_star(Test_f, Y_star_No0_test[[f]], TRUE)
    } else if (foresttype == "causal-survival") {
      Y_star_No0_distribution[[f]] <- "NA"
      Y_star_No0_distribution_test[[f]] <- "NA"
    } 

    #-------------------------------------------training set----------------------------------------------------------------
    Y_star_summary[[f]] <- summary(Y_star.L[[f]])
    Y_star_distribution[[f]] <- GG_Y_star(Train_f, Y_star.L[[f]], F)
    #-------------------------------------------test set----------------------------------------------------------------
    Y_star_summary_test[[f]] <- summary(Y_star_test.L[[f]])
    Y_star_distribution_test[[f]] <- GG_Y_star(Test_f, Y_star_test.L[[f]], F)


    # ==============================     iCSF for CV training data   ==============================
    # check the top of this file: SUBGROUP_PIPLINE
    # to get subgroup decisions G_D, and models build from G_D to predict Y*
    
    SG_D[[f]] <- SUBGROUP_PIPELINE( X = f_raw_key[[f]]$X,
                                    Y = f_raw_key[[f]]$Y,
                                    W = f_raw_key[[f]]$W,
                                    D =  if(foresttype=="causal-survival") f_raw_key[[f]]$D1 else NULL, 
                                    Y.hat =  if(foresttype=="causal") Y.hat_train[[f]] else NULL, 
                                    W.hat =  if(foresttype=="causal") W.hat_train[[f]] else NULL,
                                    W.hat_test = if(foresttype=="causal") W.hat_test[[f]] else NULL,
                                    selected_f.idx = selected_f.idx.L[[f]],
                                    Y_star = Y_star.L[[f]],
                                    treeNo = treeNo,
                                    iterationNo = iterationNo,
                                    Ntrain = nrow(Train_f), 
                                    Train_ID = Train_ID_f,
                                    Test_ID = Test_ID_f,
                                    variable_type,
                                    split_val_round_posi = split_val_round_posi )

    vote_D5_tree.syn[[f]] <- SG_D[[f]]$vote_D5_tree.syn
    vote_D4_tree.syn[[f]] <- SG_D[[f]]$vote_D4_tree.syn
    vote_D3_tree.syn[[f]] <- SG_D[[f]]$vote_D3_tree.syn
    vote_D2_tree.syn[[f]] <- SG_D[[f]]$vote_D2_tree.syn

    vote_D5_subgroup.L[[f]] <- (SG_D[[f]]$vote_D5_subgroup)
    vote_D4_subgroup.L[[f]] <- (SG_D[[f]]$vote_D4_subgroup)
    vote_D3_subgroup.L[[f]] <- (SG_D[[f]]$vote_D3_subgroup)
    vote_D2_subgroup.L[[f]] <- (SG_D[[f]]$vote_D2_subgroup)

    stability_D5_T_r[[f]] <- SG_D[[f]]$stability_D5_T_r
    stability_D4_T_r[[f]] <- SG_D[[f]]$stability_D4_T_r
    stability_D3_T_r[[f]] <- SG_D[[f]]$stability_D3_T_r
    stability_D2_T_r[[f]] <- SG_D[[f]]$stability_D2_T_r

    Deci_Final_iGRF.tran.tr[[f]] <- SG_D[[f]]$Deci_Final_iGRF.tran.tr

    model.g2.tran[[f]] <- Deci_Final_iGRF.tran.tr[[f]]$model.g2
    model.g3.tran[[f]] <- Deci_Final_iGRF.tran.tr[[f]]$model.g3
    model.g4.tran[[f]] <- Deci_Final_iGRF.tran.tr[[f]]$model.g4
    model.g5.tran[[f]] <- Deci_Final_iGRF.tran.tr[[f]]$model.g5
    model.m.tran[[f]] <- Deci_Final_iGRF.tran.tr[[f]]$model.basic

    Test_ID_SG_iGRF[[f]] <- SG_D[[f]]$Test_ID_SG_iGRF

    # Function that does prepare data that 
    # 1) ready to apply the formulas including interacting terms between treatment and factor subgroup deicision variable;
    # 2) transformed outcome
    test_data.tran[[f]] <- SGMODEL_DATA(Test_ID_SG_iGRF[[f]], "transform", Y_star_test.L[[f]])$dat_ID_SG_df


    Ncol_g2345= ncol(test_data.tran[[f]] %>% dplyr::select(dplyr::any_of(c("G2", "G3", "G4", "G5"))) )
    # GET PREDICTED VALUES FROM DIFFERENT MODELS
    #--------------------------------------------------------------------------- --------------------
    # using lm to predict transformed outcome (continuous):
    prediction_data <- test_data.tran[[f]]
    test_data.tran[[f]]$predict.g2.tran <- predict(model.g2.tran[[f]], newdata = prediction_data)
    test_data.tran[[f]]$predict.g3.tran <- predict(model.g3.tran[[f]], newdata = prediction_data)
    test_data.tran[[f]]$predict.g4.tran <- predict(model.g4.tran[[f]], newdata = prediction_data)
    test_data.tran[[f]]$predict.g5.tran <- predict(model.g5.tran[[f]], newdata = prediction_data)
    test_data.tran[[f]]$predict.m.tran <- predict(model.m.tran[[f]], newdata = prediction_data)
    # calcualte performance across resamples

    # Y_star is renamed as Y:
    mse_per_fold.g2.tran[[f]] <- caret::postResample(pred = test_data.tran[[f]]$predict.g2.tran, obs = test_data.tran[[f]]$Y)
    mse_per_fold.g3.tran[[f]] <- caret::postResample(pred = test_data.tran[[f]]$predict.g3.tran, obs = test_data.tran[[f]]$Y)
    mse_per_fold.g4.tran[[f]] <- caret::postResample(pred = test_data.tran[[f]]$predict.g4.tran, obs = test_data.tran[[f]]$Y)
    mse_per_fold.g5.tran[[f]] <- caret::postResample(pred = test_data.tran[[f]]$predict.g5.tran, obs = test_data.tran[[f]]$Y)
    mse_per_fold.m.tran[[f]] <- caret::postResample(pred = test_data.tran[[f]]$predict.m.tran, obs = test_data.tran[[f]]$Y)
    #--------------------------------------------------------------------------- --------------------
  } # f loop over

  ##############################
  # f iteration ends
  ##############################
  vote_D5_subgroup.L <<- vote_D5_subgroup.L
  vote_D4_subgroup.L <<- vote_D4_subgroup.L
  vote_D3_subgroup.L <<- vote_D3_subgroup.L
  vote_D2_subgroup.L <<- vote_D2_subgroup.L
  
  stability_D2_T_r <<- stability_D2_T_r
  stability_D3_T_r <<- stability_D3_T_r
  stability_D4_T_r <<- stability_D4_T_r
  stability_D5_T_r <<- stability_D5_T_r
  ##############################  
  # f iteration ends
  ##############################  
  # Bind together, add MSE
  
  #This function returns the mean MSE value across CV for main effect model, has nothing to do with HTE or SG decision!
  mse_all_folds.m.tran <- CVBIAS_MAIN  (mse_per_fold.m.tran)
  # Bind together, add MSE
  


  cv_sg_majority_D2 <- CV_SG_MAJORITY(vote_D2_subgroup.L, stability_D2_T_r, K)
  cv_sg_majority_D3 <- CV_SG_MAJORITY(vote_D3_subgroup.L, stability_D3_T_r, K)
  cv_sg_majority_D4 <- CV_SG_MAJORITY(vote_D4_subgroup.L, stability_D4_T_r, K)
  cv_sg_majority_D5 <- CV_SG_MAJORITY(vote_D5_subgroup.L, stability_D5_T_r, K)

  # the stability across CV for D2,D3,D4,and D5 SG
  stability_D2_CV <- round(cv_sg_majority_D2$stability_CV, 3)
  stability_D3_CV <- round(cv_sg_majority_D3$stability_CV, 3)
  stability_D4_CV <- round(cv_sg_majority_D4$stability_CV, 3)
  stability_D5_CV <- round(cv_sg_majority_D5$stability_CV, 3)

  # the stability of final SG in the CV (if plurality vote applied in CV due to different SG, then this is for the voted SG in CV )
  # e.g. if 3 of 5 CV D2 SG are the same, then the stability is the mean of the 3 stability scores of the 3 D2 SG
  stability_D2_vote <<- round(mean(c(unlist(stability_D2_T_r [c( cv_sg_majority_D2$selected_CV_idx) ] ))), 3)
  stability_D3_vote <<- round(mean(c(unlist(stability_D3_T_r [c( cv_sg_majority_D3$selected_CV_idx) ] ))), 3)
  stability_D4_vote <<- round(mean(c(unlist(stability_D4_T_r [c( cv_sg_majority_D4$selected_CV_idx) ] ))), 3)
  stability_D5_vote <<- round(mean(c(unlist(stability_D5_T_r [c( cv_sg_majority_D5$selected_CV_idx) ] ))), 3)
  
  stability_D2345_vote = cbind(stability_D2_vote, stability_D3_vote, stability_D4_vote, stability_D5_vote) %>% as.data.frame() #%>% knitr::kable()
  
  stability_D2345_CV = cbind(stability_D2_CV, stability_D3_CV, stability_D4_CV, stability_D5_CV) %>% as.data.frame() #%>% knitr::kable()
  
  stability_vote_across_CV = cbind(stability_D2_T_r, stability_D3_T_r, stability_D4_T_r, stability_D5_T_r) %>% as.data.frame() 

  vote_D2_subgroup.L.majority <- cv_sg_majority_D2$majority_CV
  vote_D3_subgroup.L.majority <- cv_sg_majority_D3$majority_CV
  vote_D4_subgroup.L.majority <- cv_sg_majority_D4$majority_CV
  vote_D5_subgroup.L.majority <- cv_sg_majority_D5$majority_CV

  # This function returns the mean MSE value of those majority voted subgroup decisions across CV for depth=2,3,4,and 5
  mse_all_folds.g2.tran <- CVBIAS_D_MAJORITY(vote_D2_subgroup.L, stability_D2_T_r, K, mse_per_fold.g2.tran)
  mse_all_folds.g3.tran <- CVBIAS_D_MAJORITY(vote_D3_subgroup.L, stability_D3_T_r, K, mse_per_fold.g3.tran)
  mse_all_folds.g4.tran <- CVBIAS_D_MAJORITY(vote_D4_subgroup.L, stability_D4_T_r, K, mse_per_fold.g4.tran)
  mse_all_folds.g5.tran <- CVBIAS_D_MAJORITY(vote_D5_subgroup.L, stability_D5_T_r, K, mse_per_fold.g5.tran)

  #inverse CV stability score weight
  mse_all_folds.g2.tran_icvsw <- mse_all_folds.g2.tran/stability_D2_CV 
  mse_all_folds.g3.tran_icvsw <- mse_all_folds.g3.tran/stability_D3_CV
  mse_all_folds.g4.tran_icvsw <- mse_all_folds.g4.tran/stability_D4_CV
  mse_all_folds.g5.tran_icvsw <- mse_all_folds.g5.tran/stability_D5_CV
  #ATE_table <- ATE_all %>% dplyr::mutate(SubgroupID="NA", Definition="Overall Population") 
  #--------------------------------------------------------------------------------------------------------------------------------------------------
  #Original, without any stability weight
  PICK_CV_ori <- PICK_CV(mse_all_folds.m.tran, 
                         mse_all_folds.g2.tran, mse_all_folds.g3.tran, mse_all_folds.g4.tran, mse_all_folds.g5.tran, 
                         vote_D2_subgroup.L, vote_D3_subgroup.L, vote_D4_subgroup.L, vote_D5_subgroup.L,
                         stability_D2_T_r, stability_D3_T_r,  stability_D4_T_r,  stability_D5_T_r,
                         K )
  
  PICK_CV_icvsw <- PICK_CV(mse_all_folds.m.tran, 
                           mse_all_folds.g2.tran_icvsw, mse_all_folds.g3.tran_icvsw, mse_all_folds.g4.tran_icvsw, mse_all_folds.g5.tran_icvsw, 
                           vote_D2_subgroup.L, vote_D3_subgroup.L, vote_D4_subgroup.L, vote_D5_subgroup.L,
                           stability_D2_T_r, stability_D3_T_r,  stability_D4_T_r,  stability_D5_T_r,
                           K )

  e_iGRF_CV <- Sys.time()
  time_iGRF_CV <- difftime(e_iGRF_CV, s_iGRF_CV, units = "secs")


    return(list(
      time_iGRFCV = time_iGRF_CV,
      PS_distribution = PS_distribution,
      IPTW_distribution = IPTW_distribution,
      Y_star_distribution = Y_star_distribution,
      Y_star_No0_distribution = Y_star_No0_distribution,
      PS_distribution_test = PS_distribution_test,
      IPTW_distribution_test = IPTW_distribution_test,
      Y_star_distribution_test = Y_star_distribution_test,
      Y_star_No0_distribution_test = Y_star_No0_distribution_test,
      vote_D2_subgroup.CVmajority = vote_D2_subgroup.L.majority,
      vote_D3_subgroup.CVmajority = vote_D3_subgroup.L.majority,
      vote_D4_subgroup.CVmajority = vote_D4_subgroup.L.majority,
      vote_D5_subgroup.CVmajority = vote_D5_subgroup.L.majority,
      stability_D2345_CV = stability_D2345_CV,
      stability_D2345_vote = stability_D2345_vote,
      stability_vote_across_CV = stability_vote_across_CV,
      selectedSG_ori = PICK_CV_ori$selectedSG,
      selectedSG_stability_ori = PICK_CV_ori$selectedSG_wt, 
      selectedSG_icvsw             = PICK_CV_icvsw$selectedSG ,
      selectedSG_stability_icvsw   = PICK_CV_icvsw$selectedSG_wt,
      vote_D2_SG.L = vote_D2_subgroup.L,
      vote_D3_SG.L = vote_D3_subgroup.L,
      vote_D4_SG.L = vote_D4_subgroup.L,
      vote_D5_SG.L = vote_D5_subgroup.L
    ))
 
}
