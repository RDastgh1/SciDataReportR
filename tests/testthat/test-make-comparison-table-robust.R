test_that("Welch ANOVA is the default and classical inference remains available", {
  set.seed(920)
  df_Test <- data.frame(g = factor(rep(1:3,c(10,30,60))))
  df_Test$y <- rnorm(100,sd = ifelse(df_Test$g == "1", 4, 1))
  tbl <- MakeComparisonTable(df_Test, "g", "y")
  expect_equal(tbl$Results$PValue, oneway.test(quote(y ~ g), df_Test)$p.value)
  expect_match(tbl$table_body$Test, "Welch ANOVA")
  expect_match(tbl$table_body$Notes, "SDs")
  old <- MakeComparisonTable(df_Test, "g", "y", anova_method = "classical")
  expect_equal(old$Results$PValue, anova(lm(y ~ g, df_Test))[1,"Pr(>F)"])
  df_Test$y[df_Test$g == "1"] <- 0
  failed <- suppressWarnings(MakeComparisonTable(df_Test,"g","y"))
  expect_true(is.na(failed$Results$PValue))
  expect_match(failed$table_body$Notes, "Zero within-group")
})

test_that("default HC3 t tests match independently computed moment degrees of freedom", {
  set.seed(921)
  df_Test <- data.frame(g = factor(rep(c("A","B"),c(10,50))), x = rnorm(60))
  df_Test$y <- df_Test$x + rnorm(60,sd = ifelse(df_Test$g=="A",3,1))
  fit <- lm(y ~ g+x, df_Test)
  design <- model.matrix(fit)
  weights <- design %*% solve(crossprod(design))
  residual_projection <- diag(60) - tcrossprod(weights,design)
  scaled <- residual_projection * (weights[,2]/diag(residual_projection))
  df <- sum(scaled^2)^2 / sum(crossprod(scaled)^2)
  t_value <- unname(coef(fit)[2]/sqrt(sandwich::vcovHC(fit,type="HC3")[2,2]))
  tbl <- MakeComparisonTable(df_Test,"g","y",covariates="x",AddPairwise=TRUE)
  expect_equal(tbl$table_body$p.value, 2*pt(-abs(t_value),df))
  expect_equal(tbl$table_body$p.value,tbl$table_body$pw_1)
  expect_equal(tbl$Results$PValue, rep(tbl$table_body$p.value,2))
  withr::local_options(contrasts = c("contr.sum","contr.poly"))
  directed <- MakeComparisonTable(df_Test,"g","y",covariates="x",alternative="greater")
  expect_equal(directed$Results$PValue,pt(t_value,df,lower.tail=FALSE))
})

test_that("diagnostics report exclusions, sparse cells, skew and collinearity without changing inference", {
  set.seed(922)
  df_Test <- data.frame(g=factor(rep(1:2,each=30)),y=rnorm(60),b=rep(c(0,1),each=30))
  df_Test$x <- as.numeric(df_Test$g) + rnorm(60,sd=0.01)
  df_Test$y[1:8] <- NA
  df_Test$y[9] <- 100
  df_Test$x[10] <- NA
  tbl <- suppressWarnings(MakeComparisonTable(df_Test,"g",c("y","b"),covariates="x"))
  df_D <- tbl$Diagnostics
  expect_equal(df_D$Complete,c(21,30,29,30))
  expect_equal(df_D$MissingOutcome,c(8,0,0,0))
  expect_match(df_D$Flags[1],"missingness")
  expect_match(df_D$Flags[1],"skew")
  expect_match(df_D$Flags[1],"predicted")
  expect_match(df_D$Flags[3],"Sparse")
  plain <- MakeComparisonTable(df_Test,"g","y",covariates="x",diagnostics=FALSE)
  expect_null(plain$Diagnostics)
  expect_equal(plain$Results$PValue,tbl$Results$PValue[1])
})

test_that("Firth uses penalized LR for separated binary outcomes and group pairs", {
  skip_if_not_installed("logistf")
  df_Test <- data.frame(g=factor(rep(1:3,each=20)), x=rep(1:5,12))
  df_Test$b <- as.numeric(df_Test$g=="2")
  tbl <- suppressWarnings(MakeComparisonTable(df_Test,"g","b",covariates="x",
    binary_method="firth",AddPairwise=TRUE,PairwiseMethod="none"))
  fit <- logistf::logistf(b~g+x,data=df_Test,pl=FALSE)
  expected <- logistf::logistftest(fit,test=2:3)$prob
  expect_equal(tbl$table_body$p.value,unname(expected),tolerance=1e-10)
  expect_true(is.finite(tbl$table_body$pw_1))
  expect_true(is.na(tbl$table_body$pw_2))
  df_Test <- droplevels(df_Test[1:40,])
  df_Test$b <- factor(df_Test$b,labels=c("No","Yes"))
  greater <- MakeComparisonTable(df_Test,"g","b",covariates="x",binary_method="firth",alternative="greater")
  expect_lt(greater$Results$PValue,0.001)
})

test_that("log-scale analyses preserve labels, input data and one common scale", {
  df_Test <- data.frame(g = factor(rep(1:2,each=12)),y=exp(seq_len(24)/5))
  attr(df_Test$y, "label") <- "Biomarker"
  original <- df_Test
  tbl <- MakeComparisonTable(df_Test,"g","y",log_vars="y",AddPairwise=TRUE)
  expect_identical(df_Test,original)
  expect_equal(tbl$table_body$label,"ln(Biomarker)")
  expect_true(all(tbl$Results$OutcomeLabel=="ln(Biomarker)"))
  expect_equal(tbl$table_body$p.value,t.test(log(y)~g,df_Test)$p.value)
  expect_equal(tbl$table_body$pw_1,tbl$table_body$p.value)
  expect_equal(tbl$Diagnostics$SD, rep(sd((1:12)/5),2))
  df_Test$y[1] <- 0
  expect_error(MakeComparisonTable(df_Test,"g","y",log_vars="y"),"positive finite")
})

test_that("joint HC3 uses the full covariance moment and is invariant to reference group", {
  set.seed(926)
  df_Test <- data.frame(g = factor(rep(1:3,c(10,30,60))), x = rnorm(100))
  df_Test$y <- df_Test$x + rnorm(100,sd = ifelse(df_Test$g=="1",3,1))
  fit <- lm(y ~ g+x,df_Test)
  design <- model.matrix(fit)
  weights <- design %*% solve(crossprod(design))
  projection <- diag(100) - tcrossprod(weights,design)
  a <- weights[,2:3] / diag(projection)
  gram <- a %*% solve(crossprod(a,diag(projection) * a)) %*% t(a)
  eta <- 3 / sum((projection * gram)^2)
  covariance <- sandwich::vcovHC(fit,type="HC3")[2:3,2:3]
  beta <- coef(fit)[2:3]
  wald <- drop(crossprod(beta,solve(covariance,beta)))
  expected <- pf(wald * (eta - 1)/(2 * eta),2,eta-1,lower.tail=FALSE)
  tbl <- MakeComparisonTable(df_Test,"g","y",covariates="x")
  expect_equal(tbl$Results$PValue,expected,tolerance=1e-10)
  df_Test$g <- relevel(df_Test$g,"2")
  expect_equal(MakeComparisonTable(df_Test,"g","y",covariates="x")$Results$PValue,
               expected,tolerance=1e-10)
})
