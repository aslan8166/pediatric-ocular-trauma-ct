# model/ altında Rscript --vanilla generate_synthetic.R ile çalıştırılır.
# Kurgusal üretim parametreleri kullanır. Kaynak veri dosyası okumaz.
set.seed(81573)
n_children <- 48L
person <- c(seq_len(n_children), 1L, 2L, 3L, 4L)
n <- length(person)
ots <- sample(20:100, n, replace = TRUE)
ct <- sample(0:6, n, replace = TRUE)
child_error <- rnorm(n_children, 0, 0.16)
visual <- (100 - ots) * 0.015 + ct * 0.12 + child_error[person] + rnorm(n, 0, 0.27)
low <- order(visual, decreasing = TRUE)[1:5]
visual <- round(pmax(0, pmin(1.3, visual)), 2)
visual[low] <- c(2.3, 2, 2, 1.8, 1.8)
type <- rep("chart", n)
type[low] <- "low_vision"
# Yapay örneğe çıkarılmış bir göz ve farklı sütunlarda eksiklik ekle.
removed <- integer(n)
removed[8L] <- 1L
visual[c(8L, 14L)] <- NA_real_
ots[c(21L, 29L)] <- NA_integer_
ct[37L] <- NA_integer_
type[c(8L, 14L)] <- NA_character_
synthetic <- data.frame(patient_id = sprintf("SIM_C%03d", person),
                        eye_id = sprintf("SIM_E%03d", seq_len(n)),
                        removed = removed, ots_raw = ots, ct6 = ct,
                        va6_logmar = visual, va6_type = type)
write.csv(synthetic, "synthetic_eyes.csv", na = "", row.names = FALSE)
