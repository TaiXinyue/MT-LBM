# Invoked from the repository-level command.
run_simulations <- function(args, root) {
  plan_only <- '--plan' %in% args
  args <- args[args != '--plan']
  if(length(args) < 2L || length(args) > 4L)
    stop('Usage: Rscript run.R simulation FAMILY STUDY [DGP] [SIZE] [--plan]',call.=FALSE)
  source(file.path(root,'simulations','core.R'),local=TRUE)
  plan <- simulation_plan(tolower(args[1]),tolower(args[2]),if(length(args)>=3L)toupper(args[3])else 'TT')
  if(length(args)==4L) {
    n <- suppressWarnings(as.numeric(args[4]))
    if(plan$study!='size' || !n %in% plan$design$m) stop('Choose a published matrix size for the size study.')
    plan$design <- plan$design[plan$design$m==n,,drop=FALSE]
    plan$scenarios <- plan$scenarios[plan$design$scenario]
    plan$name <- paste0(plan$name,'_n',n)
  }
  print(plan$design, row.names=FALSE)
  cat(sprintf('%d replications, seed %d, %d KM starts, at most %d iterations.\n',
              plan$control$replications,plan$control$seed,plan$control$fit$n_starts,plan$control$fit$max_iter))
  if(plan_only) return(invisible(plan))
  run_experiment(plan$name,plan$scenarios,plan$control,plan=plan)
}
