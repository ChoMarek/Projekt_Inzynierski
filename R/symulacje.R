library(ggplot2)
library(stabledist)
library(knitr)

# USTAWIENIA

M <- 10000
liczebnosci <- c(20, 50, 100, 200)
p <- c(0.95, 0.99, 0.999)
estymatory <- c("HF", "Hutson", "HD", "JRS")

# ROZKŁADY

rozklady <- list(
  list(nazwa = "t3", etykieta = "italic(t)[3]", tex = "$t_3$",
       losuj = function(n) rt(n, 3),
       F = function(q) pt(q, 3),
       Q = function(u) qt(u, 3)),
  list(nazwa = "t7", etykieta = "italic(t)[7]", tex = "$t_7$",
       losuj = function(n) rt(n, 7),
       F = function(q) pt(q, 7),
       Q = function(u) qt(u, 7)),
  list(nazwa = "S(1.3;0)", etykieta = '"S(1,3; 0; 0; 1)"',
       tex = "$S(1{,}3;\\,0;\\,0;\\,1)$",
       losuj = function(n) rstable(n, 1.3, 0, pm = 1),
       F = function(q) pstable(q, 1.3, 0, pm = 1),
       Q = function(u) qstable(u, 1.3, 0, pm = 1, tol = 1e-12)),
  list(nazwa = "S(1.3;0.5)", etykieta = '"S(1,3; 0,5; 0; 1)"',
       tex = "$S(1{,}3;\\,0{,}5;\\,0;\\,1)$",
       losuj = function(n) rstable(n, 1.3, 0.5, pm = 1),
       F = function(q) pstable(q, 1.3, 0.5, pm = 1),
       Q = function(u) qstable(u, 1.3, 0.5, pm = 1, tol = 1e-12)),
  list(nazwa = "S(1.8;0)", etykieta = '"S(1,8; 0; 0; 1)"',
       tex = "$S(1{,}8;\\,0;\\,0;\\,1)$",
       losuj = function(n) rstable(n, 1.8, 0, pm = 1),
       F = function(q) pstable(q, 1.8, 0, pm = 1),
       Q = function(u) qstable(u, 1.8, 0, pm = 1, tol = 1e-12)),
  list(nazwa = "S(1.8;0.5)", etykieta = '"S(1,8; 0,5; 0; 1)"',
       tex = "$S(1{,}8;\\,0{,}5;\\,0;\\,1)$",
       losuj = function(n) rstable(n, 1.8, 0.5, pm = 1),
       F = function(q) pstable(q, 1.8, 0.5, pm = 1),
       Q = function(u) qstable(u, 1.8, 0.5, pm = 1, tol = 1e-12))
)

nazwy_rozkladow <- sapply(rozklady, function(r) r$nazwa)
etykiety <- setNames(sapply(rozklady, function(r) r$etykieta), nazwy_rozkladow)
etykiety_tex <- setNames(sapply(rozklady, function(r) r$tex), nazwy_rozkladow)

# ESTYMATORY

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

# Estymator Harrella-Davisa
hd_kwantyl <- function(x, p) {
  xs <- sort(x)
  n <- length(xs)
  i <- 1:n
  
  sapply(p, function(u) {
    a <- (n + 1) * u
    b <- (n + 1) * (1 - u)
    sum((pbeta(i / n, a, b) - pbeta((i - 1) / n, a, b)) * xs)
  })
}

# Jokiel-Rokita i Siedlaczek (wariant M)
q_jrs <- function(x, p) {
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

# Oszacowania wszystkich estymatorów dla jednej próby
oszacowania <- function(x) {
  n <- length(x)
  
  data.frame(
    p = p,
    HF = ifelse(p < 1 - 1 / n, quantile(x, p, type = 8, names = FALSE), NA),
    Hutson = sapply(p, function(u) Hutson(x, u)),
    HD = hd_kwantyl(x, p),
    JRS = q_jrs(x, p)
  )
}

# SYMULACJE

symuluj <- function(r, n) {
  wyniki <- lapply(1:M, function(i) {
    set.seed(1000 + i)
    x <- r$losuj(n)
    d <- oszacowania(x)
    d$iteracja <- i
    d
  })
  
  d <- do.call(rbind, wyniki)
  d$rozklad <- r$nazwa
  d$n <- n
  print(paste(r$nazwa, "n =", n))
  d
}

surowe <- do.call(rbind, lapply(rozklady, function(r) {
  do.call(rbind, lapply(liczebnosci, function(n) symuluj(r, n)))
}))

# Format długi: jeden wiersz = jedno oszacowanie
dane <- do.call(rbind, lapply(estymatory, function(e) {
  data.frame(rozklad = surowe$rozklad, n = surowe$n,
             iteracja = surowe$iteracja, p = surowe$p,
             estymator = e, oszacowanie = surowe[[e]])
}))
dane <- subset(dane, !is.na(oszacowanie))

# Kwantyle teoretyczne
kwantyle <- do.call(rbind, lapply(rozklady, function(r) {
  data.frame(rozklad = r$nazwa, p = p, Q = r$Q(p))
}))

dane <- merge(dane, kwantyle, by = c("rozklad", "p"))
dane$blad <- dane$oszacowanie - dane$Q

# Wartość dystrybuanty w oszacowaniu (kryterium Zielińskiego)
dane$F_osz <- NA
for (r in rozklady) {
  w <- dane$rozklad == r$nazwa
  dane$F_osz[w] <- r$F(dane$oszacowanie[w])
}

# MIARY DOKŁADNOŚCI

podsumowanie <- do.call(rbind, lapply(
  split(dane, list(dane$rozklad, dane$n, dane$estymator, dane$p), drop = TRUE),
  function(d) {
    pudelko <- boxplot.stats(d$blad)$stats
    data.frame(
      rozklad = d$rozklad[1], n = d$n[1], estymator = d$estymator[1],
      p = d$p[1], Q = d$Q[1],
      bias = mean(d$blad),
      mse = mean(d$blad^2),
      fmad = mean(abs(d$F_osz - d$p)),
      niedoszacowania = 100 * mean(d$blad < 0),
      bias_mcse = sd(d$blad) / sqrt(M),
      mse_mcse = sd(d$blad^2) / sqrt(M),
      fmad_mcse = sd(abs(d$F_osz - d$p)) / sqrt(M),
      wasy_dol = pudelko[1], kwartyl1 = pudelko[2], mediana = pudelko[3],
      kwartyl3 = pudelko[4], wasy_gora = pudelko[5],
      odstajace = 100 * mean(d$blad < pudelko[1] | d$blad > pudelko[5]),
      blad_min = min(d$blad), blad_max = max(d$blad)
    )
  }
))

write.csv(podsumowanie, "sym_podsumowanie.csv", row.names = FALSE)

# TABELE

options(knitr.kable.NA = "--")

zapisz_tabele <- function(tabela, plik, podpis, etykieta) {
  writeLines(kable(
    tabela,
    format = "latex",
    digits = 4,
    row.names = FALSE,
    caption = podpis,
    label = etykieta,
    format.args = list(decimal.mark = ","),
    position = "H",
    escape = FALSE,
    vline = "",
    linesep = ""
  ), plik)
}

tabela_kwantyli <- data.frame(
  Rozkład = etykiety_tex,
  sapply(p, function(u) kwantyle$Q[kwantyle$p == u])
)
names(tabela_kwantyli) <- c("Rozkład", "$p=0{,}95$", "$p=0{,}99$", "$p=0{,}999$")

zapisz_tabele(tabela_kwantyli, "sym_kwantyle.tex",
              "Kwantyle teoretyczne $Q_F(p)$ rozkładów generujących dane.",
              "sym_kwantyle")

tabela_fmad <- function(u) {
  d <- subset(podsumowanie, p == u)
  t <- expand.grid(n = liczebnosci, rozklad = nazwy_rozkladow,
                   stringsAsFactors = FALSE)
  for (e in estymatory) {
    t[[e]] <- sapply(seq_len(nrow(t)), function(k) {
      w <- d$fmad[d$rozklad == t$rozklad[k] & d$n == t$n[k] & d$estymator == e]
      if (length(w) == 0) NA else w
    })
  }
  t <- t[, colSums(!is.na(t)) > 0]
  t$rozklad <- etykiety_tex[t$rozklad]
  t$rozklad[duplicated(t$rozklad)] <- ""
  names(t)[1:2] <- c("$n$", "Rozkład")
  t[c(2, 1, 3:ncol(t))]
}

zapisz_tabele(tabela_fmad(0.95), "sym_fmad_p095.tex",
              "Kryterium Zielińskiego $\\widehat{\\mathrm{FMAD}}$ dla $p=0{,}95$. Znak -- oznacza, że estymatora HF nie stosowano.",
              "sym_fmad_p095")

zapisz_tabele(tabela_fmad(0.99), "sym_fmad_p099.tex",
              "Kryterium Zielińskiego $\\widehat{\\mathrm{FMAD}}$ dla $p=0{,}99$. Znak -- oznacza, że estymatora HF nie stosowano.",
              "sym_fmad_p099")

zapisz_tabele(tabela_fmad(0.999), "sym_fmad_p0999.tex",
              "Kryterium Zielińskiego $\\widehat{\\mathrm{FMAD}}$ dla $p=0{,}999$.",
              "sym_fmad_p0999")

# WYKRESY

motyw <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "top")

kolory <- c("HF" = "#257de0", "Hutson" = "#f47230",
            "HD" = "#00b894", "JRS" = "#f2a600")

liczby <- function(x) {
  format(x, big.mark = " ", decimal.mark = ",", scientific = FALSE,
         drop0trailing = TRUE, trim = TRUE)
}

podsumowanie$panel <- paste0(etykiety[podsumowanie$rozklad], '*",  p = ',
                             sub(".", ",", podsumowanie$p, fixed = TRUE), '"')
podsumowanie$panel <- factor(
  podsumowanie$panel,
  levels = paste0(rep(etykiety, each = 3), '*",  p = ',
                  sub(".", ",", p, fixed = TRUE), '"')
)
podsumowanie$estymator <- factor(podsumowanie$estymator, levels = estymatory)

rysuj_miare <- function(miara, opis, skala_log = FALSE) {
  wykres <- ggplot(podsumowanie,
                   aes(x = n, y = .data[[miara]], colour = estymator,
                       shape = estymator, linetype = estymator)) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    facet_wrap(~panel, ncol = 3, scales = "free_y", labeller = label_parsed) +
    scale_x_log10(breaks = liczebnosci) +
    scale_colour_manual(values = kolory) +
    labs(x = "Liczebność próby n", y = opis,
         colour = "Estymator", shape = "Estymator", linetype = "Estymator") +
    motyw
  
  if (skala_log) {
    wykres + scale_y_log10(labels = liczby)
  } else {
    wykres + scale_y_continuous(labels = liczby)
  }
}

wykres_bias <- rysuj_miare("bias", "Obciążenie empiryczne") +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.35)
wykres_mse <- rysuj_miare("mse", "Empiryczny MSE", skala_log = TRUE)
wykres_fmad <- rysuj_miare("fmad", "Kryterium Zielińskiego FMAD", skala_log = TRUE)
wykres_niedoszacowania <- rysuj_miare("niedoszacowania",
                                      "Odsetek niedoszacowań (%)") +
  geom_hline(yintercept = 50, colour = "grey55", linewidth = 0.35)

wykres_pudelka <- ggplot(subset(podsumowanie, n == 50),
                         aes(x = estymator, fill = estymator)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.35) +
  geom_boxplot(aes(ymin = wasy_dol, lower = kwartyl1, middle = mediana,
                   upper = kwartyl3, ymax = wasy_gora),
               stat = "identity", width = 0.6) +
  facet_wrap(~panel, ncol = 3, scales = "free", labeller = label_parsed) +
  scale_fill_manual(values = kolory) +
  scale_y_continuous(labels = liczby) +
  labs(x = NULL, y = "Błąd oszacowania") +
  motyw + theme(legend.position = "none")

print(wykres_fmad)
print(wykres_bias)
print(wykres_niedoszacowania)
print(wykres_mse)
print(wykres_pudelka)

# Wszystkie wykresy w jednym pliku PDF (jedna strona = jeden wykres)
grDevices::cairo_pdf("sym_wykresy.pdf", width = 8.2, height = 10.5,
                     onefile = TRUE)
print(wykres_fmad)
print(wykres_niedoszacowania)
print(wykres_bias)
print(wykres_mse)
print(wykres_pudelka)
dev.off()

# Obserwacje odstające dla n = 50
print(subset(podsumowanie, n == 50,
             select = c(rozklad, p, estymator, wasy_dol, kwartyl1, kwartyl3,
                        wasy_gora, odstajace, blad_min, blad_max)),
      row.names = FALSE, digits = 3)
