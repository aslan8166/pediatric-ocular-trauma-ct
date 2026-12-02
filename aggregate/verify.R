# Özgün toplu veriyle yeniden hesaplanan sonuçların denetimi.
# Rscript --vanilla aggregate/verify.R
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
here <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
source(file.path(here, "analyze.R"), encoding = "UTF-8")
x <- analytic_results
expect <- function(observed, expected, tol = 1e-9) {
  stopifnot(isTRUE(all.equal(as.numeric(observed), as.numeric(expected), tolerance = tol)))
}
expect(x$bt6$events, c(3, 7))
expect(x$bt6$total, c(45, 10))
# Fisher'ın iki yönlü olasılığı, sabit marjinler altında hipergeometrik toplamdan.
probs <- dhyper(0:10, 10, 45, 10)
expect(x$fisher_p, sum(probs[probs <= dhyper(7, 10, 45, 10) * (1 + 1e-12)]))
expect(x$va$eyes, c(12,9,37,7,4,31,9,7,11,3,2,26))
expect(x$va$total, rep(c(58,42,27,31), each = 3))
# Görme düzeylerinin alt ve üst güven sınırları 25 Kasım tez arşivinden.
expect(x$va$lower, c(12.2514839694906,8.38449195301804,50.9275237048117,
                     8.31591664639807,3.76622488055739,58.9312692942281,
                     18.6432614987157,13.1703745619072,24.5147570743956,
                     3.34646441631974,1.78747835219146,67.3656460412067))
expect(x$va$upper, c(32.7692179214834,26.9339808598925,74.9450871700241,
                     30.6040027446488,22.065105808571,84.697359712167,
                     52.1752394926799,44.6785713145531,59.2732990319353,
                     24.8999384433928,20.7186367362981,92.9073755566347))
cat("Doğrulandı: iki BT6 grubu, 12 görme hücresi ve iki yönlü Fisher testi.\n")
