# Load with source("simulations/core.R", local = environment()).
.sim_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
if (!length(.sim_files)) stop('Load simulations/core.R with source().')
.sim_root <- dirname(normalizePath(tail(.sim_files, 1)[[1]], winslash='/'))
project_root <- local({ path <- .sim_root; function() path })
for (.sim_file in c('numerics.R', 'topology.R', 'data_generation.R', 'initialization.R',
                    'design.R', 'metrics.R', 'external_trees.R', 'reporting.R',
                    'runner.R', 'package_fit.R')) {
  sys.source(file.path(.sim_root, 'R', .sim_file), envir=environment())
}
rm(.sim_files,.sim_root,.sim_file)
