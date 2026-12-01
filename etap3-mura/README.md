# Etap 3 – algorytm MURA (Gąsior 2017)

Podstawowa implementacja Algorytmu 1 (MURA – *Multi-domain Utility-based Rate Allocation*)
z artykułu: D. Gąsior, *Nash Equilibrium of Capacity Allocation Game for Autonomic Multi-domain
Software Defined Networks*, ISAT 2017.

## Uruchomienie

```
pip install -r requirements.txt
python mura.py              # przykład z Etapu 2
python mura.py losowy       # losowa sieć (ziarno 1)
python mura.py losowy 67    # losowa sieć z ziarnem 67
```

Ziarno (*seed*) ustala losowanie: ta sama liczba zawsze daje tę samą sieć.
Pozostałe parametry (N, D, ALPHA, zakresy losowania, tolerancja) zmienia się na początku
pliku `mura.py`, w sekcji `PARAMETRY`.

---

## Jak czytać wynik w konsoli

Przykład: `python mura.py losowy 67`

```
Losowa sieć (seed=67): N=8, D=3, L=11, R=23, w tym 11 międzydomenowych
```
Opis sieci: N węzłów, D domen, L łączy, R przepływów. Przepływy międzydomenowe przechodzą
przez więcej niż jedną domenę i tylko one sprawiają, że algorytm potrzebuje kilku iteracji.

```
MURA:
  iteracja   1: max |x_max - x| =  3643.2057   Q = [2949.89 4715.81 1437.65]
  iteracja   2: max |x_max - x| =     0.0000   Q = [2949.89 4715.81 1437.65]
  zatrzymanie po 2 iteracjach
```
Jedna linia na iterację:
- `max |x_max - x|` to największa różnica między limitem `x_max` a prędkością `x`
  przepływu międzydomenowego. Algorytm zatrzymuje się, gdy spadnie ona poniżej 0,001 Mb/s.
- `Q` to wypłaty domen (Q_1, Q_2, …), czyli łączne zadowolenie przepływów w każdej domenie.

```
  przepływ  międzydomenowy   x_min        x
         1             nie    1.79     881.81
```
Wynik dla każdego przepływu: czy jest międzydomenowy, jego minimalna prędkość `x_min`
i prędkość `x` przydzielona przez algorytm [Mb/s].

```
  domena   Q_d (MURA)   najlepsza odpowiedź   zysk
       1    2949.8865             2949.8865   0.0e+00
  => RÓWNOWAGA NASHA: żadna domena nie zyska na zmianie
```
Test równowagi: dla każdej domeny jej wypłata w wyniku MURA oraz najlepsza wypłata, jaką
mogłaby osiągnąć, zmieniając sama swoje przydziały. Zysk ≈ 0 (np. `5.0e-07` to błąd
numeryczny) dla każdej domeny oznacza równowagę Nasha.

Dla przykładu z Etapu 2 program dodatkowo uruchamia MURA z różnymi startami `x_max` dla
przepływu A i pokazuje, że prowadzą one do różnych równowag o różnym dobrobycie SW.

---

## Opis kodu (`mura.py`)

### Reprezentacja sieci

Sieć to słownik (`dict`) z polami (oznaczenia jak w Tabeli 1 artykułu):

| pole | znaczenie |
| --- | --- |
| `C[l]` | pojemność łącza l |
| `dom[l]` | numer domeny łącza l (0, 1, …, D−1); odpowiada e^(link)_ld |
| `A[r, l]` | macierz tras a_rl: 1, gdy przepływ r przechodzi przez łącze l |
| `w[r]` | priorytet przepływu r |
| `xmin[r]` | minimalna prędkość przepływu r (wymaganie QoS) |
| `D` | liczba domen |
| `nazwy` | etykiety przepływów do wypisywania |

Współczynnik β_r przyjmujemy równy 1 dla wszystkich przepływów (tak jak w symulacjach w artykule),
więc nie ma go w słowniku.

### `phi(x)`
Funkcja użyteczności φ z artykułu: x^(1−α)/(1−α), a dla α = 1 logarytm naturalny.

### `przyklad_etap2()`
Sieć z Etapu 2 wpisana na sztywno: łącze 1 (C = 100) w domenie 1, łącze 2 (C = 40) w domenie 2;
przepływ A przez oba łącza, przepływ B tylko przez łącze 1; α = 0,5, w = 1, x_min = 10.
Znany wynik to A = 40, B = 60.

### `losowa_siec(seed)`
1. Liczba łączy L = ½·ρ·N(N−1), jak w artykule.
2. Węzły 0…N−1 dzieli na D możliwie równych grup, czyli domen.
3. Losuje graf o N węzłach i L krawędziach (`networkx.gnm_random_graph`), aż będzie spójny.
4. Każde łącze dostaje domenę. Łącze między dwiema domenami trafia losowo do jednej z nich
   (nasze założenie, artykuł tego nie precyzuje). Losowanie powtarza się, aż każda domena
   ma co najmniej jedno łącze.
5. Losuje liczbę przepływów R z przedziału od ½·θ·N(N−1) do 1½·θ·N(N−1). Każdy przepływ
   łączy losową parę węzłów najkrótszą ścieżką, co wypełnia macierz `A`.
6. Losuje C ~ U(1000, 10000), w ~ U(1, 10), x_min ~ U(1, 10) (to ostatnie to nasze założenie).
7. Sprawdza założenie z artykułu (kontrola dopuszczania): suma minimów na każdym łączu nie
   przekracza jego pojemności.

### `przeplywy_domeny(siec, d)`, `miedzydomenowe(siec)`, `wyplaty(siec, x)`
- `przeplywy_domeny` zwraca numery przepływów korzystających z choć jednego łącza domeny d
  (e^(req)_rd = 1).
- `miedzydomenowe` zwraca maskę przepływów przechodzących przez więcej niż jedną domenę.
- `wyplaty` liczy Q_d = Σ w_r·φ(x_r) po przepływach domeny d, dla każdej domeny.

### `zadanie_domeny(siec, d, xmax)` – zadanie jednego kontrolera (wzór (2) w artykule)

Kontroler domeny d wybiera przydział y_r dla każdego swojego przepływu:

```
max  Σ_{r w domenie d}  w_r · φ(y_r)
przy  Σ_{r na łączu l} y_r ≤ C_l     dla każdego łącza l domeny d
      x_min,r ≤ y_r ≤ x_max,r
```

Dlaczego jedna zmienna y_r na przepływ, a nie osobna dla każdego łącza: zadanie (2) w artykule
wymaga, żeby przepływ miał ten sam przydział na wszystkich łączach danej domeny. Wtedy minimum
po tych łączach to po prostu y_r. C̃_l z artykułu (niezdefiniowane) przyjmujemy jako C_l.

Szczegóły techniczne:
- zadanie jest wypukłe, rozwiązuje je `cvxpy` z solverem Clarabel;
- zmienne są przeskalowane przez największą pojemność w domenie (z = y / s), żeby solver
  liczył na liczbach rzędu 1; nie zmienia to rozwiązania;
- solver dostaje dokładne tolerancje (1e-10). Przy domyślnych wynik wypadał minimalnie
  poniżej x_max, x_max malało co iterację o ten błąd i algorytm nie mógł się zatrzymać;
- wartości różniące się od x_max tylko błędem numerycznym (< 1e-6 względnie) są
  ustawiane dokładnie na x_max;
- funkcja zwraca wektor długości R z przydziałami (NaN dla przepływów spoza domeny).

### `mura(siec, xmax_start=None, pokaz=True)` – Algorytm 1

| krok w artykule | w kodzie |
| --- | --- |
| 1: x_max ← ∞ | x_max = najmniejsza pojemność na trasie (Twierdzenie 1 na to pozwala); opcjonalnie `xmax_start` dla przepływów międzydomenowych |
| 3: każda domena rozwiązuje (2) | pętla `for d in range(D)`: `zadanie_domeny(siec, d, xmax)` |
| 4: x_rl ← min po trasie | `x[f] = np.minimum(x[f], y[f])`: prędkość = najmniejszy przydział od domen na trasie |
| 5–7: stop, gdy x_max = x | `roznica <= EPS` (tolerancja 0,001 Mb/s zamiast dokładnej równości) |
| 8: x_max ← x | `xmax[multi] = x[multi]`, tylko dla przepływów międzydomenowych (jak w artykule) |

Zwraca prędkości przepływów `x` i liczbę iteracji. Przy `pokaz=True` wypisuje każdą iterację.
Po `MAX_ITER` iteracjach (domyślnie 1000) zatrzymuje się z ostrzeżeniem.

### `sprawdz_rownowage(siec, x)` – test najlepszej odpowiedzi

Według artykułu (s. 223): jeśli przydziały pozostałych domen są ustalone, rozwiązanie zadania (2)
z x_max = przydział przepływu na łączach innych domen jest najlepszą odpowiedzią domeny d.
Funkcja dla każdej domeny:
1. ustawia x_max: dla przepływów międzydomenowych ich obecną prędkość (tyle przepuszczają
   inne domeny), dla pozostałych najmniejszą pojemność na trasie;
2. rozwiązuje zadanie domeny, czyli liczy najlepszą możliwą wypłatę;
3. porównuje ją z obecną wypłatą Q_d.

Jeśli żadna domena nie zyskuje (z tolerancją 1e-4 względnie), wynik jest równowagą Nasha.
Test nie zakłada, że algorytm działa poprawnie: sprawdza wynik niezależnie.

### `tabela(siec, x)` i blok `if __name__ == "__main__"`
Wypisywanie tabeli przepływów oraz obsługa argumentów z konsoli (`losowy`, ziarno).
Dla przykładu z Etapu 2 dodatkowo pętla po startach `x_max` = 40, 30, 20, 10.

---

## Założenia własne (artykuł ich nie precyzuje)

- C̃_l w zadaniu (2) traktujemy jako C_l.
- Warunek stopu: tolerancja 0,001 Mb/s zamiast dokładnej równości; limit 1000 iteracji.
- Start: zamiast ∞ najmniejsza pojemność na trasie (dopuszcza to Twierdzenie 1).
- β_r = 1 (jak w symulacjach w artykule).
- Generator: losowy graf spójny zamiast modelu Bu–Towsley; węzły dzielone na D równych grup;
  łącze między domenami należy losowo do jednej z nich; x_min ~ U(1, 10) Mb/s.

## Sprawdzenie

84 losowe sieci (N/D = 7/2, 8/3, 9/4, 10/5, 7/5, 10/2; θ = 0,3 i 0,7; po 7 ziaren):
algorytm zawsze się zatrzymuje (mediana 9,5 iteracji, maksimum 40) i za każdym razem test
potwierdza równowagę Nasha.

Kod przygotowany z wykorzystaniem AI (Claude) – zgodnie z regulaminem należy to zaznaczyć.
