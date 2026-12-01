# STWSING – projekt: gra alokacji przepustowości w wielodomenowych sieciach SDN

Projekt z przedmiotu „Specjalistyczne technologie w sieciach informatycznych nowej generacji” (PWr),
temat 6: D. Gąsior, *Nash Equilibrium of Capacity Allocation Game for Autonomic Multi-domain
Software Defined Networks*, ISAT 2017.

## Zawartość

| Katalog | Co zawiera |
| --- | --- |
| `etap3-mura/` | implementacja algorytmu MURA (Etap 3) – szczegóły w `etap3-mura/README.md` |
| `prezentacje/` | prezentacje PDF do kolejnych etapów |
| `prezentacje/zrodla/` | źródła prezentacji (LaTeX Beamer, kompilacja: `pdflatex`) |

## Szybki start

```
cd etap3-mura
pip install -r requirements.txt
python mura.py              # przykład z Etapu 2
python mura.py losowy 67    # losowa sieć z ziarnem 67
```

## Etapy

- Etap 1 – opis słowny problemu (prezentacja w Canvie)
- Etap 2 – model matematyczny i sformułowanie gry
- Etap 3 – implementacja algorytmu MURA i poszukiwanie równowagi
- Etap 4 – narzędzie do generacji rozwiązania globalnego, plan badań
- Etap 5 – wyniki badań, wnioski

Fragmenty kodu i prezentacji przygotowane z wykorzystaniem AI (Claude) – zgodnie z regulaminem
przedmiotu należy to zaznaczyć.
