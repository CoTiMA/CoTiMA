# Preserve legacy Stan calls while using ctsem 4's sampling interface.
.ctmaStanSamplingArgs <- function(args,
    ctsem_version=utils::packageVersion("ctsem"),
    sample_control_api="sampleControl"%in%names(formals(ctsem::ctFit)),
    detected_cores=parallel::detectCores()) {
  if(utils::compareVersion(as.character(ctsem_version),"4.0.0")<0) return(args)
  if("ctstanmodel"%in%names(args) && !"model"%in%names(args)) {
    args["model"]<-args["ctstanmodel"]
    args["ctstanmodel"]<-NULL
  }
  if(!isTRUE(sample_control_api)) return(args)
  optimize<-if("optimize"%in%names(args)) args[["optimize"]] else TRUE
  if(isTRUE(optimize)) {
    # Stan's explicit maxneeded policy still uses chains to size its core
    # budget, even for optimization. Preserve that resource choice first.
    if(identical(args[["cores"]],"maxneeded")) {
      sample<-args[["sampleControl"]];control<-args[["control"]]
      chains<-sample[["chains"]]
      if(is.null(chains) && !"chains"%in%names(sample)) chains<-control[["chains"]]
      if(is.null(chains)) chains<-args[["chains"]]
      if(is.null(chains)) chains<-2L
      args$cores<-max(1,min(as.integer(chains)[1L],detected_cores-1))
    }
    args[c("iter","chains","warmup","control","sampleControl")]<-NULL
    return(args)
  }
  if(!isFALSE(optimize)) return(args)
  control<-args[["control"]]
  sample<-args[["sampleControl"]]
  if(is.null(control)) control<-list()
  if(is.null(sample)) sample<-list()
  for(x in list(control,sample)) {
    if(!is.list(x)|| (length(x) && (is.null(names(x)) ||
        anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))))
      stop("Stan sampler controls must be named lists without duplicate entries.",call.=FALSE)
  }
  # Same precedence as ctsem: explicit sampleControl, then control;
  # a NULL iter/chains entry falls back to its legacy top-level value.
  merged<-sample
  for(name in setdiff(names(control),names(sample))) merged[name]<-control[name]
  for(name in c("iter","chains")) {
    if(is.null(merged[[name]]) && name%in%names(args)) merged[name]<-args[name]
  }
  # Current ctsem's Stan branch passes warmup to rstan via ..., while
  # sampleControl's remaining entries become rstan's control list.
  if(!is.null(merged[["warmup"]])) args$warmup<-merged[["warmup"]]
  merged["warmup"]<-NULL
  args[c("iter","chains","control","sampleControl")]<-NULL
  if(length(merged)) args$sampleControl<-merged
  args
}
