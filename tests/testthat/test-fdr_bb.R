test_that("bb2014 validates inputs", {
  mtx_p <- matrix(c(0.01, 0.02, 0.5, 0.6), nrow = 2, dimnames = list(c("f1", "f2"), NULL))

  expect_error(bb2014(as.data.frame(mtx_p), p_screen = c(f1 = 0.01, f2 = 0.5)),
               "must be a matrix")
  expect_error(bb2014(mtx_p, p_screen = c(0.01, 0.5, 0.2)),
               "same length")
  expect_error(bb2014(mtx_p, p_screen = c(f1 = 0.01, f2 = 1.5)),
               "valid p-values")
  expect_error(bb2014(mtx_p, p_screen = c(0.01, 0.5)),
               "must be provided")
  expect_error(bb2014(mtx_p, p_screen = c(f2 = 0.01, f1 = 0.5)),
               "identical and in the same order")
})

# The two-step procedure run directly at level a: the reference for adj_p
run_procedure <- function(mtx_p, p_screen, a) {
  s <- p.adjust(p_screen, method = "BH")
  sel <- !is.na(s) & s <= a
  level <- a * sum(sel) / sum(!is.na(s))
  rej <- array(FALSE, dim(mtx_p), dimnames(mtx_p))
  for (i in which(sel)) {
    b <- p.adjust(mtx_p[i, ], method = "BH")
    rej[i, ] <- !is.na(b) & b <= level
  }
  rej
}

calls <- function(adj_p, a) !is.na(adj_p) & adj_p <= a

make_case <- function(seed, type) {
  set.seed(seed)
  m <- sample(c(1, 2, 7, 40, 200), 1)
  n <- sample(1:6, 1)
  signal <- runif(m) < runif(1)
  p_screen <- ifelse(signal, rbeta(m, 0.15, 8), runif(m))
  mtx_p <- matrix(ifelse(signal & runif(m * n) < 0.6, rbeta(m * n, 0.2, 8), runif(m * n)),
                  m, n, dimnames = list(paste0("f", seq_len(m)), paste0("h", seq_len(n))))
  if (type == "all_selected") p_screen <- p_screen * 1e-6
  if (type == "none_selected") p_screen <- 0.9 + p_screen / 10
  if (type == "ties") {
    p_screen <- signif(p_screen, 1)
    mtx_p[] <- signif(mtx_p, 1)
  }
  if (type == "na") {
    mtx_p[runif(m * n) < 0.2] <- NA
    p_screen[runif(m) < 0.2] <- NA
  }
  names(p_screen) <- rownames(mtx_p)
  list(mtx_p = mtx_p, p_screen = p_screen)
}

types <- c("mixed", "all_selected", "none_selected", "ties", "na")
alphas <- c(0.01, 0.05, 0.1, 0.2)

test_that("adj_p <= a is exactly the set the procedure rejects at level a", {
  for (type in types) {
    for (seed in 1:100) {
      x <- make_case(seed, type)
      res <- bb2014(x$mtx_p, x$p_screen)
      for (a in alphas) {
        expect_identical(calls(res$adj_p, a), run_procedure(x$mtx_p, x$p_screen, a),
                         info = paste(type, seed, a))
      }
    }
  }
})

test_that("adj_p is the smallest level at which the procedure rejects", {
  for (type in types) {
    for (seed in 1:20) {
      x <- make_case(seed, type)
      adj_p <- bb2014(x$mtx_p, x$p_screen)$adj_p
      for (j in head(which(!is.na(adj_p)), 25)) {
        a <- adj_p[j]
        expect_true(run_procedure(x$mtx_p, x$p_screen, a * (1 + 1e-9))[j])
        expect_false(run_procedure(x$mtx_p, x$p_screen, a * (1 - 1e-9))[j])
      }
    }
  }
})

test_that("rejections are nested across increasing levels", {
  for (type in types) {
    x <- make_case(3, type)
    adj_p <- bb2014(x$mtx_p, x$p_screen)$adj_p
    levels <- seq(0.001, 1, length.out = 60)
    direct <- lapply(levels, function(a) run_procedure(x$mtx_p, x$p_screen, a))
    for (k in seq_along(levels)[-1]) {
      expect_true(all(direct[[k - 1]] <= direct[[k]]))
      expect_identical(calls(adj_p, levels[k]), direct[[k]])
    }
  }
})

test_that("adj_p never exceeds 1 and is NA only where there is no p-value", {
  mtx_p <- matrix(c(1, 1, NA, 0.5, 1, NA, NA, NA), nrow = 4,
                  dimnames = list(paste0("f", 1:4), c("h1", "h2")))
  p_screen <- c(f1 = 1, f2 = 1, f3 = 1, f4 = NA)

  adj_p <- bb2014(mtx_p, p_screen)$adj_p

  expect_true(all(adj_p <= 1, na.rm = TRUE))
  expect_equal(is.na(adj_p), is.na(mtx_p) | row(mtx_p) == 4)
})

test_that("bb2014 returns values for unselected families and reports the selection at alpha", {
  mtx_p <- matrix(
    c(0.001, 0.002, 0.003, 0.6, 0.7, 0.8),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("f1", "f2"), c("h1", "h2", "h3"))
  )
  p_screen <- c(f1 = 0.001, f2 = 0.9)

  res <- bb2014(mtx_p, p_screen, alpha = 0.05)

  expect_equal(res$selected, c(f1 = 1))
  expect_equal(res$alpha_star, 0.05 * 1 / 2)
  expect_false(anyNA(res$adj_p))
  expect_true(all(res$adj_p["f2", ] > 0.05))
  expect_identical(dimnames(res$adj_p), dimnames(mtx_p))
})

test_that("bb2014 excludes families without a screening p-value from m", {
  x <- make_case(11, "na")
  keep <- !is.na(x$p_screen)

  res <- bb2014(x$mtx_p, x$p_screen)
  res_filtered <- bb2014(x$mtx_p[keep, , drop = FALSE], x$p_screen[keep])

  expect_identical(res$adj_p[keep, , drop = FALSE], res_filtered$adj_p)
  expect_identical(res$alpha_star, res_filtered$alpha_star)
  expect_true(all(is.na(res$adj_p[!keep, ])))
})

test_that("adj_p agrees with the procedure when a p-value lies on the boundary", {
  m <- 200
  mtx_p <- matrix(0.9, m, 1, dimnames = list(paste0("f", seq_len(m)), "h1"))
  mtx_p[1, ] <- 0.07
  p_screen <- setNames(c(rep(1e-8, 140), rep(0.9, 60)), rownames(mtx_p))

  adj_p <- bb2014(mtx_p, p_screen)$adj_p

  expect_true(run_procedure(mtx_p, p_screen, 0.1)[1])
  expect_lte(adj_p[1], 0.1)
})
