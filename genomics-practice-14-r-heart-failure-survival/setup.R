#!/usr/bin/env Rscript
if (getRversion() < '4.4.0') stop('Use R 4.4 or newer; tested with R 4.6.0')
if (!requireNamespace('survival', quietly = TRUE)) {
  install.packages('survival', repos = 'https://cloud.r-project.org')
}
if (as.character(packageVersion('survival')) != '3.8.12') {
  warning('Validation used survival 3.8-12; your version is ', packageVersion('survival'),
          '. Record the version and review any numerical differences.')
}
cat('R:', as.character(getRversion()), '; survival:', as.character(packageVersion('survival')), '\n')
