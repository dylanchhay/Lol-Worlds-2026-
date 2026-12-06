# Data, Laplace fitting and forecasting for Lol_hierarchical_improved.Rmd
library(tidyverse)
six_leagues  <- c("CBLOL", "LCK", "LCP", "LCS", "LEC", "LPL")
worlds_start <- as.POSIXct("2026-10-15 18:16:33", tz = "UTC")
lpl_qualifier <- c("13506-13506", "13507-13507", "13508-13508")

games <- read_csv("../../data/2026_LoL_esports_match_data_from_OraclesElixir.csv",
                  show_col_types = FALSE, guess_max = 2e5) |>
  filter(position == "team") |>
  mutate(played_at = as.POSIXct(date, tz = "UTC"),
         league = if_else(league %in% "WLDs" & played_at < worlds_start &
           str_remove(gameid, "_game_[0-9]+$") %in% lpl_qualifier, "LPL", league)) |>
  filter(league %in% c(six_leagues, "FST", "MSI", "EWC", "WLDs")) |>
  transmute(gameid, played_at, league, gamelength, side = str_to_lower(side),
            team = str_trim(teamname), win = result, gold = totalgold,
            g15 = golddiffat15) |>
  pivot_wider(id_cols = c(gameid, played_at, league, gamelength), names_from = side,
              values_from = c(team, win, gold, g15), names_glue = "{side}_{.value}") |>
  mutate(gpm = (blue_gold - red_gold) / (gamelength / 60)) |>
  filter(league == "WLDs" | played_at < worlds_start) |>
  arrange(played_at, gameid)

teams <- games |> filter(league %in% six_leagues) |>
  pivot_longer(c(blue_team, red_team), values_to = "team") |>
  distinct(team, home = league) |> arrange(team)
stopifnot(!anyDuplicated(teams$team), !anyDuplicated(games$gameid),
          all(games$blue_win + games$red_win == 1), !anyNA(games$gpm))
nT <- nrow(teams); k <- 1 + 6 + nT
home_id <- match(teams$home, six_leagues)

games <- games |>
  mutate(blue = match(blue_team, teams$team), red = match(red_team, teams$team)) |>
  filter(!is.na(blue), !is.na(red)) |>          # drops EWC games with outside teams
  mutate(cross = home_id[blue] != home_id[red], t1 = pmin(blue, red), t2 = pmax(blue, red),
         sgn = if_else(blue == t1, 1, -1)) |>
  group_by(league, t1, t2) |>                   # same pair, next game within 4 h = same series
  mutate(ser = cumsum(is.na(lag(played_at)) |
                        as.numeric(difftime(played_at, lag(played_at), units = "hours")) > 4)) |>
  ungroup() |> mutate(series = paste(league, t1, t2, ser))

pre    <- games |> filter(league != "WLDs")
worlds <- games |> filter(league == "WLDs")
stopifnot(max(pre$played_at) < min(worlds$played_at), nrow(worlds) == 98)
core <- pre |> filter(league != "EWC")          # the 2,552 games used so far

design <- function(d) {
  X <- matrix(0, nrow(d), k); X[, 1] <- 1; i <- seq_len(nrow(d))
  for (s in 1:2) { id <- list(d$blue, d$red)[[s]]; v <- c(1, -1)[s]
    a <- cbind(i, 1 + home_id[id]); X[a] <- X[a] + v
    b <- cbind(i, 7 + id); X[b] <- X[b] + v }
  X
}

# likelihood: "win", "joint" (win + margin) or "margin" (margin only)
# params (outer): log sigma_L, log sigma_T, [log sigma_u], [log b, log sigma_m]
fit <- function(d, like = "win", m = NULL, series = FALSE) {
  X <- design(d); y <- d$blue_win; n <- nrow(d)
  use_y <- like != "margin"; use_m <- like != "win"
  if (use_m) { raw <- d[[m]]; ok <- !is.na(raw); c0 <- mean(raw[ok]); s0 <- sd(raw[ok])
    mm <- ifelse(ok, (raw - c0) / s0, 0) } else ok <- rep(FALSE, n)
  si <- match(d$series, unique(d$series)); nS <- max(si); Z <- d$sgn
  Xd <- X; Xd[, 1] <- 0                          # strength difference without alpha
  th0 <- rep(0, k + 1); u0 <- rep(0, nS)         # last element of theta: margin intercept
  inner <- function(par) {
    sL <- exp(par[1]); sT <- exp(par[2]); j <- 3
    su <- if (series) { j <- 4; exp(par[3]) } else 0
    b <- sm <- 1
    if (use_m) { b <- if (like == "joint") exp(par[j]) else 1
      sm <- exp(par[j + (like == "joint")]) }
    prec <- c(1, rep(sL^-2, 6), rep(sT^-2, nT), 1); th <- th0; u <- u0
    XY <- cbind(X, 0); XM <- cbind(b * Xd, 1)
    obj <- function(th, u) {
      e <- drop(XY %*% th) + Z * u[si]; v <- -sum(prec * th^2) / 2
      if (use_y) v <- v + sum(y * e + plogis(-e, log.p = TRUE))
      if (use_m) { r <- mm - drop(XM %*% th) - b * Z * u[si]
        v <- v - sum(r[ok]^2) / (2 * sm^2) - sum(ok) * log(sm) }
      if (series) v <- v - sum(u^2) / (2 * su^2)
      v }
    for (it in 1:60) {
      e <- drop(XY %*% th) + Z * u[si]; p <- plogis(e)
      wy <- if (use_y) p * (1 - p) else rep(0, n); gy <- if (use_y) y - p else rep(0, n)
      wm <- if (use_m) ok / sm^2 else rep(0, n)
      gm <- if (use_m) wm * (mm - drop(XM %*% th) - b * Z * u[si]) else rep(0, n)
      H <- crossprod(XY * sqrt(wy)) + crossprod(XM * sqrt(wm)); diag(H) <- diag(H) + prec
      g <- drop(crossprod(XY, gy) + crossprod(XM, gm)) - prec * th
      if (series) {
        D <- drop(rowsum(wy + b^2 * wm, si)) + su^-2
        B <- rowsum(XY * (wy * Z) + XM * (b * wm * Z), si)
        gu <- drop(rowsum(Z * gy + b * Z * gm, si)) - u / su^2
        Hs <- H - crossprod(B / sqrt(D)); st <- drop(solve(Hs, g - crossprod(B, gu / D)))
        du <- (gu - drop(B %*% st)) / D
      } else { Hs <- H; D <- 1; st <- drop(solve(Hs, g)); du <- 0 * u }
      f <- 1; o0 <- obj(th, u)
      while (obj(th + f * st, u + f * du) < o0 - 1e-9 && f > 1e-4) f <- f / 2
      th <- th + f * st; u <- u + f * du
      if (max(abs(st), abs(du)) < 1e-7) break
    }
    th0 <<- th; u0 <<- u; R <- chol(Hs)
    val <- obj(th, u) + sum(log(prec)) / 2 - sum(log(diag(R))) - sL^2 / 2 - sT^2 / 2 + par[1] + par[2]
    if (series) val <- val - nS * log(su) - sum(log(D)) / 2 - su^2 / 2 + par[3]
    list(val = val, th = th, V = chol2inv(R), su = su, b = b, sm = sm, sL = sL, sT = sT)
  }
  start <- c(log(0.8), log(0.6), if (series) log(0.3),
             if (like == "joint") log(0.5), if (use_m) log(0.9))
  o <- optim(start, function(p) -inner(p)$val, method = "L-BFGS-B",
             lower = log(0.02), upper = log(5), control = list(factr = 1e9))
  if (o$convergence != 0) warning("optimizer: ", o$message)
  c(inner(o$par), list(like = like, par = o$par))
}

znode <- qnorm((1:200 - 0.5) / 200)
forecast <- function(f, d) {
  X <- design(d)
  if (f$like == "margin") {                    # P(Blue ahead), with win-odds intercept in margin
    X[, 1] <- 0; XX <- cbind(X, 1)
    # margin is centered, so shift back by the raw mean
    return(list(m = drop(XX %*% f$th), v = rowSums((XX %*% f$V) * XX) + f$su^2 + f$sm^2))
  }
  XX <- cbind(X, 0); m <- drop(XX %*% f$th); v <- rowSums((XX %*% f$V) * XX) + f$su^2
  rowMeans(plogis(m + outer(sqrt(v), znode)))
}
predict_model <- function(d_fit, d_new, like = "win", m = NULL, series = FALSE) {
  f <- fit(d_fit, like, m, series); r <- forecast(f, d_new)
  if (like == "margin") { x <- d_fit[[m]]; r <- pnorm((r$m + mean(x, na.rm = TRUE) / sd(x, na.rm = TRUE)) / sqrt(r$v)) }
  r
}
bce <- function(p, y) -(y * log(p) + (1 - y) * log(1 - p))
cores <- max(1, parallel::detectCores() - 2)
pmap_cores <- function(x, f) {
  r <- parallel::mclapply(x, f, mc.cores = cores, mc.preschedule = FALSE)
  stopifnot(!any(map_lgl(r, inherits, "try-error"))); r
}
weeks <- seq(as.POSIXct("2026-06-01", tz = "UTC"), worlds_start, by = "7 days")
validate <- function(cfg) {        # cfg: name, like, m, series, ewc
  jobs <- expand_grid(c = seq_len(nrow(cfg)), s = weeks)
  pmap_cores(seq_len(nrow(jobs)), function(i) {
    g <- cfg[jobs$c[i], ]; s <- jobs$s[i]
    src <- if (g$ewc) pre else core
    nxt <- pre |> filter(played_at >= s, played_at < s + 7 * 86400, league != "EWC" | cross)
    if (!nrow(nxt)) return(NULL)
    p <- predict_model(filter(src, played_at < s), nxt, g$like, if (is.na(g$m)) NULL else g$m, g$series)
    tibble(name = g$name, gameid = nxt$gameid, cross = nxt$cross, ewc = nxt$league == "EWC",
           series = nxt$series, p = p, y = nxt$blue_win, loss = bce(p, nxt$blue_win))
  }) |> bind_rows()
}
summarise_val <- function(v) v |> group_by(name) |>
  summarise(main_n = sum(!ewc), main_bce = mean(loss[!ewc]), acc = mean((p >= .5)[!ewc] == y[!ewc]),
            cross_n = sum(cross), cross_bce = mean(loss[cross]), .groups = "drop")
paired_boot <- function(a, b, series) {
  d <- a - b; sm <- rowsum(cbind(d, 1), series); set.seed(431)
  bt <- replicate(5000, { i <- sample(nrow(sm), replace = TRUE); sum(sm[i, 1]) / sum(sm[i, 2]) })
  c(diff = mean(d), quantile(bt, c(.025, .975)))
}
