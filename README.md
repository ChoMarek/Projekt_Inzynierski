# Nieparametryczna estymacja funkcji kwantylowej i kwantyli ekstremalnych

Projekt inżynierski. Autorzy: Marek Cholewa, Paweł Solecki.

Praca porównuje nieparametryczne estymatory kwantyli: kwantyl próbkowy
(warianty Hyndmana–Fana), estymator Harrella–Davisa, estymator Hutsona
oraz estymatory Jokiel-Rokity. Porównanie obejmuje eksperymenty symulacyjne
i szacowanie Value at Risk dla indeksów WIG20, S&P 500 i Nikkei 225.

## Struktura repozytorium

| Ścieżka | Zawartość |
|---|---|
| `projekt_inzynierski.tex` | tekst pracy (LaTeX) |
| `R/symulacje.R` | eksperymenty symulacyjne |
| `R/analiza danych rzeczywistych.R` | analiza danych giełdowych i VaR |
| `dane/` | notowania indeksów (CSV) + podsumowanie symulacji |
| `tabele/` | tabele LaTeX generowane przez skrypty R |
| `wykresy/` | wykresy PDF generowane przez skrypty R |
