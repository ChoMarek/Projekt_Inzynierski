library(ggplot2)

wczytaj_indeks <- function(plik, indeks, kol_data, kol_zamk, format_daty) {
  surowe <- read.csv(plik, fileEncoding = "UTF-8-BOM", colClasses = "character")
  stopifnot(all(c(kol_data, kol_zamk) %in% names(surowe)))
  data <- as.Date(surowe[[kol_data]], format = format_daty)
  zamkniecie <- as.numeric(gsub(",", "", surowe[[kol_zamk]], fixed = TRUE))
  stopifnot(!anyNA(data), !anyDuplicated(data),
            all(is.finite(zamkniecie) & zamkniecie > 0))
  kolejnosc <- order(data)
  d <- data.frame(indeks, data = data[kolejnosc], zamkniecie = zamkniecie[kolejnosc])
  stopifnot(any(d$data < as.Date("2010-01-01")))
  d$zwrot <- c(NA_real_, diff(log(d$zamkniecie)))
  d <- subset(d, data >= as.Date("2010-01-01") & data <= as.Date("2025-12-31"))
  stopifnot(nrow(d) > 0, all(is.finite(d$zwrot)))
  d$strata <- -d$zwrot
  d$baza100 <- 100 * d$zamkniecie / d$zamkniecie[1]
  d
}

serie <- list(
  wczytaj_indeks("dane/wig20.csv", "WIG20", "Data", "Zamkniecie", "%Y-%m-%d"),
  wczytaj_indeks("dane/S&P.csv", "S&P 500", "Date", "Price", "%m/%d/%Y"),
  wczytaj_indeks("dane/nkx.csv", "Nikkei 225", "Data", "Zamkniecie", "%Y-%m-%d")
)
dane <- do.call(rbind, serie)
kolory <- c("WIG20" = "#9B3F14", "S&P 500" = "#204982", "Nikkei 225" = "#007568")
dane$indeks <- factor(dane$indeks, levels = names(kolory))

tabela <- do.call(rbind, lapply(serie, function(d) {
  data.frame(indeks = d$indeks[1], pierwsza_sesja = min(d$data),
             ostatnia_sesja = max(d$data), liczba_zwrotow = nrow(d),
             odch_std_pct = round(100 * sd(d$zwrot), 2))
}))
print(tabela, row.names = FALSE)

lata <- seq(as.Date("2010-01-01"), as.Date("2025-01-01"), by = "3 years")
motyw <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0))

poziomy <- ggplot(dane, aes(data, baza100, colour = indeks)) +
  geom_hline(yintercept = 100, colour = "grey60", linetype = "dashed", linewidth = 0.35) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = kolory) +
  scale_x_date(breaks = lata, date_labels = "%Y") +
  labs(title = "Przebieg indeksów giełdowych w latach 2010–2025",
       x = NULL, y = "Poziom indeksu (%)", colour = NULL,
       caption = "Źródło: opracowanie własne na podstawie danych Stooq (WIG20, Nikkei 225)\ni Investing.com (S&P 500).") +
  motyw + theme(legend.position = "top")

granica <- ceiling(max(abs(100 * dane$zwrot)) / 5) * 5
zwroty <- ggplot(dane, aes(data, 100 * zwrot, colour = indeks)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_line(linewidth = 0.24, show.legend = FALSE) +
  facet_wrap(~indeks, ncol = 1) +
  scale_colour_manual(values = kolory) +
  scale_x_date(breaks = lata, date_labels = "%Y") +
  scale_y_continuous(breaks = seq(-granica, granica, by = 5)) +
  coord_cartesian(ylim = c(-granica, granica)) +
  labs(title = "Dzienne logarytmiczne stopy zwrotu",
       x = NULL, y = "Stopa zwrotu (%)",
       caption = "Źródło: opracowanie własne na podstawie danych Stooq (WIG20, Nikkei 225)\ni Investing.com (S&P 500).") +
  motyw + theme(strip.text = element_text(face = "bold", hjust = 0))

print(poziomy)
print(zwroty)
ggsave("wykresy/poziomy_indeksow.pdf", plot = poziomy, device = grDevices::cairo_pdf,
       width = 8.2, height = 4.4)
ggsave("wykresy/stopy_zwrotu.pdf", plot = zwroty, device = grDevices::cairo_pdf,
       width = 8.2, height = 6.2)

# BEZWARUNKOWY VAR

straty_wig20 <- serie[[1]]$strata
straty_sp500 <- serie[[2]]$strata
straty_nikkei <- serie[[3]]$strata


# Hyndman-Fan
# WIG20
quantile(straty_wig20, 0.95, type = 8)
quantile(straty_wig20, 0.99, type = 8)
quantile(straty_wig20, 0.999, type = 8)

# S&P 500
quantile(straty_sp500, 0.95, type = 8)
quantile(straty_sp500, 0.99, type = 8)
quantile(straty_sp500, 0.999, type = 8)

# Nikkei 225
quantile(straty_nikkei, 0.95, type = 8)
quantile(straty_nikkei, 0.99, type = 8)
quantile(straty_nikkei, 0.999, type = 8)

# Estymator Hutsona

Hutson <- function(x, p) {
  tau <- sd(x) / sqrt(length(x))
  
  if (tau == 0) return(x[1])
  
  uniroot(
    function(q) mean(plogis((q - x) / tau)) - p,
    lower = min(x) + tau * (qlogis(p) - 1),
    upper = max(x) + tau * (qlogis(p) + 1),
    tol = 1e-10
  )$root
}

# WIG20
Hutson(straty_wig20, 0.95)
Hutson(straty_wig20, 0.99)
Hutson(straty_wig20, 0.999)

# S&P 500
Hutson(straty_sp500, 0.95)
Hutson(straty_sp500, 0.99)
Hutson(straty_sp500, 0.999)

# Nikkei 225
Hutson(straty_nikkei, 0.95)
Hutson(straty_nikkei, 0.99)
Hutson(straty_nikkei, 0.999)

library(Hmisc)

# Harrell-Davis

# WIG20
hdquantile(straty_wig20, 0.95)
hdquantile(straty_wig20, 0.99)
hdquantile(straty_wig20, 0.999)

# S&P 500
hdquantile(straty_sp500, 0.95)
hdquantile(straty_sp500, 0.99)
hdquantile(straty_sp500, 0.999)

# Nikkei 225
hdquantile(straty_nikkei, 0.95)
hdquantile(straty_nikkei, 0.99)
hdquantile(straty_nikkei, 0.999)

# Jokiel-Rokita i Siedlaczek (wariant M)

q_jrs <- function(x, p) {
  stopifnot(is.numeric(x), length(x) >= 2, all(is.finite(x)),
            all(p >= 0 & p <= 1))
  
   xs <- sort(x)
  n <- length(xs)
  
  x0 <- 1.5 * xs[1] - 0.5 * xs[2]
  xn1 <- 1.5 * xs[n] - 0.5 * xs[n - 1]
  
  ext <- c(x0, xs, xn1)
  C <- (ext[1:(n + 1)] + ext[2:(n + 2)]) / 2
  W <- diff(C)
  
  a <- ifelse(W > 0, (xs - C[1:n]) / W, 0.5)
  FM <- (1:n - 1 + (a + 1 - rev(a)) / 2) / n
  
  X <- c(as.vector(rbind(c(x0, C[2:n]), xs)), xn1)
  P <- c(as.vector(rbind((0:(n - 1)) / n, FM)), 1)
  
  keep <- !duplicated(P)
  approx(P[keep], X[keep], xout = p, ties = "ordered")$y
}

# WIG20
q_jrs(straty_wig20, 0.95)
q_jrs(straty_wig20, 0.99)
q_jrs(straty_wig20, 0.999)

# S&P 500
q_jrs(straty_sp500, 0.95)
q_jrs(straty_sp500, 0.99)
q_jrs(straty_sp500, 0.999)

# Nikkei 225
q_jrs(straty_nikkei, 0.95)
q_jrs(straty_nikkei, 0.99)
q_jrs(straty_nikkei, 0.999)


tabela_var <- function(x) {
  p <- c(0.95, 0.99, 0.999)
  
  data.frame(
    p = c("0,95", "0,99", "0,999"),
    HF = 100 * quantile(x, p, type = 8, names = FALSE),
    Hutson = 100 * c(Hutson(x, 0.95),
                     Hutson(x, 0.99),
                     Hutson(x, 0.999)),
    HD = 100 * hdquantile(x, p, names = FALSE),
    JRS = 100 * q_jrs(x, p)
  )
}

var_wig20 <- tabela_var(straty_wig20)
var_sp500 <- tabela_var(straty_sp500)
var_nikkei <- tabela_var(straty_nikkei)

print(var_wig20, row.names = FALSE)
print(var_sp500, row.names = FALSE)
print(var_nikkei, row.names = FALSE)

library(knitr)

zapisz_tabele <- function(tabela, plik, podpis, etykieta) {
  writeLines(kable(
    tabela,
    format = "latex",
    digits = 3,
    row.names = FALSE,
    caption = podpis,
    label = etykieta,
    format.args = list(decimal.mark = ",", nsmall = 3),
    position = "H",
    escape = FALSE
  ), plik)
}

zapisz_tabele(var_wig20, "tabele/var_wig20.tex",
              "Oszacowania bezwarunkowego VaR dla WIG20 (w \\%).",
              "var_wig20")

zapisz_tabele(var_sp500, "tabele/var_sp500.tex",
              "Oszacowania bezwarunkowego VaR dla S\\&P 500 (w \\%).",
              "var_sp500")

zapisz_tabele(var_nikkei, "tabele/var_nikkei.tex",
              "Oszacowania bezwarunkowego VaR dla Nikkei 225 (w \\%).",
              "var_nikkei")

p_wykres <- seq(0.95, 0.999, length.out = 200)

funkcje_kwantylowe <- function(x, indeks) {
  data.frame(
    indeks = indeks,
    p = rep(p_wykres, 4),
    estymator = rep(c("HF", "Hutson", "HD", "JRS"),
                    each = length(p_wykres)),
    VaR = 100 * c(
      quantile(x, p_wykres, type = 8),
      sapply(p_wykres, function(p) Hutson(x, p)),
      Hmisc::hdquantile(x, p_wykres),
      q_jrs(x, p_wykres)
    )
  )
}

dane_var <- rbind(
  funkcje_kwantylowe(straty_wig20, "WIG20"),
  funkcje_kwantylowe(straty_sp500, "S&P 500"),
  funkcje_kwantylowe(straty_nikkei, "Nikkei 225")
)

dane_var$indeks <- factor(
  dane_var$indeks,
  levels = c("WIG20", "S&P 500", "Nikkei 225")
)

wykres_var <- ggplot(dane_var,
                     aes(x = p, y = VaR,
                         colour = estymator,
                         linetype = estymator)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~indeks, ncol = 1) +
  scale_x_continuous(
    breaks = c(0.95, 0.97, 0.99, 0.999),
    labels = c("0,95", "0,97", "0,99", "0,999")
  ) +
  labs(
    x = "Rząd kwantyla p",
    y = "VaR (%)",
    colour = "Estymator",
    linetype = "Estymator"
  ) +
  motyw +
  theme(legend.position = "top")

print(wykres_var)

ggsave("wykresy/var_bezwarunkowy.pdf",
       plot = wykres_var,
       device = grDevices::cairo_pdf,
       width = 8.2, height = 6.5)


library(rugarch)


zwroty_wig20 <- 100 * serie[[1]]$zwrot
zwroty_sp500 <- 100 * serie[[2]]$zwrot
zwroty_nikkei <- 100 * serie[[3]]$zwrot

spec <- ugarchspec(
  variance.model = list(
    model = "sGARCH",
    garchOrder = c(1, 1)
  ),
  mean.model = list(
    armaOrder = c(0, 0),
    include.mean = TRUE
  ),
  distribution.model = "norm"
)

garch_wig20 <- ugarchfit(
  spec = spec,
  data = zwroty_wig20,
  solver = "hybrid"
)

garch_sp500 <- ugarchfit(
  spec = spec,
  data = zwroty_sp500,
  solver = "hybrid"
)

garch_nikkei <- ugarchfit(
  spec = spec,
  data = zwroty_nikkei,
  solver = "hybrid"
)

garch_wig20@fit$convergence
garch_sp500@fit$convergence
garch_nikkei@fit$convergence

round(coef(garch_wig20), 6)
round(coef(garch_sp500), 6)
round(coef(garch_nikkei), 6)

persistence(garch_wig20)
persistence(garch_sp500)
persistence(garch_nikkei)

show(garch_wig20)
show(garch_sp500)
show(garch_nikkei)

z_wig20 <- as.numeric(residuals(garch_wig20, standardize = TRUE))
z_sp500 <- as.numeric(residuals(garch_sp500, standardize = TRUE))
z_nikkei <- as.numeric(residuals(garch_nikkei, standardize = TRUE))

oblicz_acf <- function(z, indeks, rodzaj) {
  wynik <- acf(z, lag.max = 20, plot = FALSE)
  
  data.frame(
    indeks = indeks,
    rodzaj = rodzaj,
    opoznienie = as.numeric(wynik$lag)[-1],
    acf = as.numeric(wynik$acf)[-1],
    granica = 1.96 / sqrt(length(z))
  )
}

dane_acf <- rbind(
  oblicz_acf(z_wig20, "WIG20", "Standaryzowane reszty"),
  oblicz_acf(z_wig20^2, "WIG20", "Kwadraty reszt"),
  oblicz_acf(z_sp500, "S&P 500", "Standaryzowane reszty"),
  oblicz_acf(z_sp500^2, "S&P 500", "Kwadraty reszt"),
  oblicz_acf(z_nikkei, "Nikkei 225", "Standaryzowane reszty"),
  oblicz_acf(z_nikkei^2, "Nikkei 225", "Kwadraty reszt")
)

dane_acf$indeks <- factor(
  dane_acf$indeks,
  levels = c("WIG20", "S&P 500", "Nikkei 225")
)

dane_acf$rodzaj <- factor(
  dane_acf$rodzaj,
  levels = c("Standaryzowane reszty", "Kwadraty reszt")
)

granice_acf <- unique(
  dane_acf[c("indeks", "rodzaj", "granica")]
)

wykres_acf <- ggplot(dane_acf, aes(x = opoznienie, y = acf)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(
    data = granice_acf,
    aes(yintercept = granica),
    linetype = "dashed", colour = "steelblue"
  ) +
  geom_hline(
    data = granice_acf,
    aes(yintercept = -granica),
    linetype = "dashed", colour = "steelblue"
  ) +
  geom_segment(
    aes(xend = opoznienie, y = 0, yend = acf,
        colour = indeks),
    linewidth = 0.8
  ) +
  facet_grid(indeks ~ rodzaj) +
  scale_colour_manual(values = kolory) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
  labs(
    x = "Opóźnienie (liczba sesji)",
    y = "Autokorelacja"
  ) +
  motyw +
  theme(legend.position = "none")

print(wykres_acf)

ggsave("wykresy/acf_garch.pdf",
       plot = wykres_acf,
       device = grDevices::cairo_pdf,
       width = 8.2, height = 6.2)

sigma_wig20 <- as.numeric(sigma(garch_wig20))
sigma_sp500 <- as.numeric(sigma(garch_sp500))
sigma_nikkei <- as.numeric(sigma(garch_nikkei))

dane_sigma <- rbind(
  data.frame(
    indeks = "WIG20",
    data = serie[[1]]$data,
    sigma = sigma_wig20
  ),
  data.frame(
    indeks = "S&P 500",
    data = serie[[2]]$data,
    sigma = sigma_sp500
  ),
  data.frame(
    indeks = "Nikkei 225",
    data = serie[[3]]$data,
    sigma = sigma_nikkei
  )
)

dane_sigma$indeks <- factor(
  dane_sigma$indeks,
  levels = c("WIG20", "S&P 500", "Nikkei 225")
)

wykres_sigma <- ggplot(
  dane_sigma,
  aes(x = data, y = sigma, colour = indeks)
) +
  geom_line(linewidth = 0.45, show.legend = FALSE) +
  facet_wrap(~indeks, ncol = 1) +
  scale_colour_manual(values = kolory) +
  scale_x_date(breaks = lata, date_labels = "%Y") +
  labs(
    x = NULL,
    y = "Warunkowe odchylenie standardowe (%)"
  ) +
  motyw +
  theme(
    strip.text = element_text(face = "bold", hjust = 0)
  )

print(wykres_sigma)

ggsave("wykresy/zmiennosc_warunkowa.pdf",
       plot = wykres_sigma,
       device = grDevices::cairo_pdf,
       width = 8.2, height = 6.2)

tabela_sigma <- do.call(
  rbind,
  lapply(split(dane_sigma, dane_sigma$indeks), function(d) {
    data.frame(
      Indeks = d$indeks[1],
      Minimum = min(d$sigma),
      Srednia = mean(d$sigma),
      Mediana = median(d$sigma),
      Maksimum = max(d$sigma),
      Data_maksimum = d$data[which.max(d$sigma)]
    )
  })
)

print(tabela_sigma, row.names = FALSE)

innowacje_wig20 <- -z_wig20
innowacje_sp500 <- -z_sp500
innowacje_nikkei <- -z_nikkei

p <- c(0.95, 0.99, 0.999)

kwantyle_innowacji <- function(x) {
  data.frame(
    p = p,
    HF = as.numeric(quantile(x, p, type = 8)),
    Hutson = sapply(p, function(u) Hutson(x, u)),
    HD = as.numeric(Hmisc::hdquantile(x, p)),
    JRS = q_jrs(x, p)
  )
}

kwantyle_wig20 <- kwantyle_innowacji(innowacje_wig20)
kwantyle_sp500 <- kwantyle_innowacji(innowacje_sp500)
kwantyle_nikkei <- kwantyle_innowacji(innowacje_nikkei)

View(kwantyle_wig20)
View(kwantyle_sp500)
View(kwantyle_nikkei)

prognoza_wig20 <- ugarchforecast(garch_wig20, n.ahead = 1)
prognoza_sp500 <- ugarchforecast(garch_sp500, n.ahead = 1)
prognoza_nikkei <- ugarchforecast(garch_nikkei, n.ahead = 1)

prognozy <- data.frame(
  Indeks = c("WIG20", "S&P 500", "Nikkei 225"),
  Mu = c(
    as.numeric(fitted(prognoza_wig20)),
    as.numeric(fitted(prognoza_sp500)),
    as.numeric(fitted(prognoza_nikkei))
  ),
  Sigma = c(
    as.numeric(sigma(prognoza_wig20)),
    as.numeric(sigma(prognoza_sp500)),
    as.numeric(sigma(prognoza_nikkei))
  )
)

print(prognozy)

oblicz_var_war <- function(kwantyle, mu, sigma) {
  wyniki <- kwantyle
  wyniki[, -1] <- -mu + sigma * kwantyle[, -1]
  wyniki
}

var_war_wig20 <- oblicz_var_war(
  kwantyle_wig20, prognozy$Mu[1], prognozy$Sigma[1]
)

var_war_sp500 <- oblicz_var_war(
  kwantyle_sp500, prognozy$Mu[2], prognozy$Sigma[2]
)

var_war_nikkei <- oblicz_var_war(
  kwantyle_nikkei, prognozy$Mu[3], prognozy$Sigma[3]
)

View(var_war_wig20)
View(var_war_sp500)
View(var_war_nikkei)

var_historyczny <- function(d, model, kwantyle) {
  mu <- as.numeric(coef(model)["mu"])
  sig <- as.numeric(sigma(model))
  
  do.call(rbind, lapply(seq_len(nrow(kwantyle)), function(i) {
    data.frame(
      indeks = d$indeks[1],
      data = d$data,
      p = kwantyle$p[i],
      strata = 100 * d$strata,
      HF = -mu + sig * kwantyle$HF[i],
      Hutson = -mu + sig * kwantyle$Hutson[i],
      HD = -mu + sig * kwantyle$HD[i],
      JRS = -mu + sig * kwantyle$JRS[i]
    )
  }))
}

dane_var_hist <- rbind(
  var_historyczny(serie[[1]], garch_wig20, kwantyle_wig20),
  var_historyczny(serie[[2]], garch_sp500, kwantyle_sp500),
  var_historyczny(serie[[3]], garch_nikkei, kwantyle_nikkei)
)

dane_var_hist$p <- factor(
  dane_var_hist$p,
  levels = c(0.95, 0.99, 0.999),
  labels = c("p = 0,95", "p = 0,99", "p = 0,999")
)

metody <- c("HF", "Hutson", "HD", "JRS")

rysuj_var <- function(nazwa, metoda, bezwarunkowy) {
  d <- dane_var_hist[dane_var_hist$indeks == nazwa, ]
  d$var_warunkowy <- d[[metoda]]
  poziomy <- as.numeric(sub(",", ".", bezwarunkowy$p, fixed = TRUE))
  odniesienie <- data.frame(
    p = factor(poziomy, levels = c(0.95, 0.99, 0.999),
               labels = levels(d$p)),
    var_bezwarunkowy = bezwarunkowy[[metoda]]
  )
  

  zakresy <- do.call(rbind, lapply(levels(d$p), function(poziom) {
    warunkowy <- d[d$p == poziom, metody, drop = FALSE]
    bezw <- bezwarunkowy[odniesienie$p == poziom, metody, drop = FALSE]
    data.frame(p = poziom, granica = range(unlist(warunkowy), unlist(bezw)))
  }))
  zakresy$p <- factor(zakresy$p, levels = levels(d$p))
  
  ggplot(d, aes(x = data)) +
    geom_line(aes(y = strata), colour = "grey70", linewidth = 0.25) +
    geom_line(
      aes(y = var_warunkowy, linetype = "Warunkowy VaR"),
      colour = kolory[[nazwa]],
      linewidth = 0.5
    ) +
    geom_hline(
      data = odniesienie,
      aes(yintercept = var_bezwarunkowy, linetype = "Bezwarunkowy VaR"),
      colour = "black",
      linewidth = 0.5
    ) +
    geom_blank(data = zakresy, aes(y = granica), inherit.aes = FALSE) +
    facet_wrap(~p, ncol = 1, scales = "free_y") +
    scale_linetype_manual(
      values = c("Bezwarunkowy VaR" = "dashed", "Warunkowy VaR" = "solid")
    ) +
    scale_x_date(breaks = lata, date_labels = "%Y") +
    labs(title = paste(nazwa, metoda, sep = " — "), x = NULL,
         y = "Strata / VaR (%)", linetype = NULL) +
    motyw +
    theme(
      legend.position = "top",
      strip.text = element_text(face = "bold")
    )
}

indeksy <- c(wig20 = "WIG20", sp500 = "S&P 500", nikkei = "Nikkei 225")
var_bezwarunkowy <- list(wig20 = var_wig20, sp500 = var_sp500,
                         nikkei = var_nikkei)

for (indeks in names(indeksy)) {
  for (metoda in metody) {
    wykres <- rysuj_var(indeksy[[indeks]], metoda, var_bezwarunkowy[[indeks]])
    plik <- paste0("wykresy/var_war_", indeks, "_", tolower(metoda), ".pdf")
    ggsave(plik, plot = wykres, device = grDevices::cairo_pdf,
           width = 8.2, height = 6.2)
  }
}

