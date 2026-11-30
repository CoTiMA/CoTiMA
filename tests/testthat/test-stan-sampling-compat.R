test_that("ctsem 3 and earlier ctsem 4 APIs retain legacy sampling controls", {
  a<-list(optimize=FALSE,iter=1200L,chains=3L,warmup=200L,
    control=list(adapt_delta=.9),optimcontrol=list(tol=1e-8))
  expect_identical(.ctmaStanSamplingArgs(a,"3.11.1",TRUE),a)
  expect_identical(.ctmaStanSamplingArgs(a,"4.0.0",FALSE),a)
})

test_that("optimized fits omit sampling-only controls and preserve optimizer settings", {
  for(priors in c(FALSE,TRUE)) {
    a<-list(optimize=TRUE,priors=priors,iter=1200,chains=3,warmup=200,
      control=list(adapt_delta=.9),sampleControl=list(draws=100),
      optimcontrol=list(tol=1e-9,finishsamples=3000L),cores=2L,scaleTime=1/6)
    b<-.ctmaStanSamplingArgs(a,"4.0.0",TRUE)
    expect_false(any(c("iter","chains","warmup","control","sampleControl")%in%names(b)))
    expect_identical(b$optimcontrol,a$optimcontrol)
    expect_identical(b$scaleTime,a$scaleTime)
    expect_identical(b$priors,priors)
    expect_identical(b$cores,2L)
  }
})

test_that("sampling preserves ctsem control precedence including explicit NULL", {
  a<-list(optimize=FALSE,iter=2000L,chains=4L,warmup=500L,
    control=list(iter=1500L,chains=3L,adapt_delta=.92,stepsize=.01),
    sampleControl=list(iter=2500L,chains=NULL,adapt_delta=NULL,max_treedepth=12L))
  b<-.ctmaStanSamplingArgs(a,"4.0.0",TRUE)
  expect_false(any(c("iter","chains","control")%in%names(b)))
  expect_identical(b$sampleControl$iter,2500L)
  expect_identical(b$sampleControl$chains,4L)
  expect_true("adapt_delta"%in%names(b$sampleControl))
  expect_null(b$sampleControl$adapt_delta)
  expect_identical(b$sampleControl$stepsize,.01)
  expect_identical(b$warmup,500L)
  a$sampleControl$warmup<-600L
  b<-.ctmaStanSamplingArgs(a,"4.0.0",TRUE)
  expect_identical(b$warmup,600L)
  expect_false("warmup"%in%names(b$sampleControl))
})

test_that("deprecated model alias is renamed only for ctsem 4", {
  a<-list(ctstanmodel=list(label="old"),optimize=TRUE)
  b<-.ctmaStanSamplingArgs(a,"4.0.0",TRUE)
  expect_identical(b$model,a$ctstanmodel)
  expect_false("ctstanmodel"%in%names(b))
  expect_identical(.ctmaStanSamplingArgs(a,"3.11.1",TRUE),a)
  a$model<-list(label="explicit")
  b<-.ctmaStanSamplingArgs(a,"4.0.0",TRUE)
  expect_true(all(c("model","ctstanmodel")%in%names(b)))
})

test_that("real ctsem entry point emits no compatibility warnings before fitting", {
  ns<-asNamespace("ctsem")
  skip_if_not("sampleControl"%in%names(formals(ctsem::ctFit)))
  skip_if_not(exists(".ctFitCheckControls",ns,inherits=FALSE))
  observed<-NULL
  testthat::local_mocked_bindings(.ctFitCheckControls=function(...) {
    frame<-parent.frame()
    observed<<-list(iter=get("iter",frame),chains=get("chains",frame),
      control=get("control",frame),optimcontrol=get("optimcontrol",frame),
      dots=evalq(list(...),frame))
    stop("STOP_BEFORE_FITTING",call.=FALSE)
  },.package="ctsem")
  for(opt in c(TRUE,FALSE)) {
    warnings<-character()
    err<-withCallingHandlers(tryCatch(.ctmaCtFitCompat(model=NULL,datalong=NULL,
      optimize=opt,priors=!opt,iter=1800L,chains=3L,warmup=400L,cores=1L,
      control=list(adapt_delta=.91,max_treedepth=11L),
      optimcontrol=list(tol=1e-9,finishsamples=3000L)),error=identity),
      warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
    expect_match(conditionMessage(err),"STOP_BEFORE_FITTING",fixed=TRUE)
    expect_length(warnings,0L)
    expect_identical(observed$optimcontrol,list(tol=1e-9,finishsamples=3000L))
    if(!opt) {
      expect_identical(observed$iter,1800L)
      expect_identical(observed$chains,3L)
      expect_identical(observed$control,list(adapt_delta=.91,max_treedepth=11L))
      expect_identical(observed$dots$warmup,400L)
    }
  }
})


test_that("historical ctStanFit calls rename the model alias before fitting", {
  skip_if_not("sampleControl"%in%names(formals(ctsem::ctFit)))
  skip_if_not(exists(".ctFitCheckControls",asNamespace("ctsem"),inherits=FALSE))
  testthat::local_mocked_bindings(.ctFitCheckControls=function(...) {
    stop("STOP_BEFORE_FITTING",call.=FALSE)
  },.package="ctsem")
  warnings<-character()
  err<-withCallingHandlers(tryCatch(.ctmaCtStanFitCompat(ctstanmodel=NULL,datalong=NULL,
    optimize=TRUE,iter=1000,control=list(adapt_delta=.8)),error=identity),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  expect_match(conditionMessage(err),"STOP_BEFORE_FITTING",fixed=TRUE)
  expect_length(warnings,0L)
})

test_that("ML maxneeded retains its historical chain-based core budget", {
  a<-list(optimize=TRUE,cores='maxneeded',chains=5L,
    control=list(chains=7L),sampleControl=list(chains=NULL))
  expect_equal(.ctmaStanSamplingArgs(a,'4.0.0',TRUE,16L)$cores,5)
  a$sampleControl$chains<-3L
  expect_equal(.ctmaStanSamplingArgs(a,'4.0.0',TRUE,16L)$cores,3)
  expect_identical(.ctmaStanSamplingArgs(a,'3.11.1',TRUE,16L),a)
})
