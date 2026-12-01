"""


Uruchomienie:
    python mura.py              -> przykład z Etapu 2 (wynik znamy: A=40, B=60)
    python mura.py losowy       -> losowa sieć (parametry niżej, w sekcji PARAMETRY)
    python mura.py losowy 7     -> losowa sieć z ziarnem losowości 7

Oznaczenia jak w artykule:
    C[l]      pojemność łącza l
    dom[l]    domena, do której należy łącze l
    A[r, l]   1, gdy przepływ r przechodzi przez łącze l (macierz tras a_rl)
    w[r]      priorytet przepływu r
    xmin[r]   minimalna prędkość przepływu r (wymaganie QoS)
    beta_r = 1 dla wszystkich przepływów (tak jak w symulacjach w artykule)
"""
import sys

import cvxpy as cp
import networkx as nx
import numpy as np

# ============================== PARAMETRY ==============================
ALPHA = 0.5         # parametr funkcji użyteczności phi
EPS = 1e-3          # tolerancja warunku stopu z kroku 5 [Mb/s]
MAX_ITER = 1000     # limit iteracji

# Generator losowej sieci - wartości z rozdziału 4 artykułu
N = 8               # liczba węzłów (artykuł: 7-10)
D = 3               # liczba domen (artykuł: 2-5)
RHO = 0.4           # liczba łączy L = 1/2 * RHO * N * (N-1)
THETA = 0.3         # liczba przepływów R ~ U(1/2, 3/2) * THETA * N * (N-1)
C_ZAKRES = (1000, 10000)   # pojemność łącza [Mb/s]
W_ZAKRES = (1, 10)         # priorytet
XMIN_ZAKRES = (1, 10)      # minimalna prędkość [Mb/s] - NASZE założenie, artykuł jej nie podaje
# ======================================================================


def phi(x):
    #Funkcja użyteczności phi(x) z artykułu.
    if ALPHA == 1:
        return np.log(x)
    return x ** (1 - ALPHA) / (1 - ALPHA)


# ---------------------------------------------------------------- sieci
def przyklad_etap2():
    # Przykład stosowany w prezentacji do etapu 2go
    return {
        "C": np.array([100.0, 40.0]),
        "dom": np.array([0, 1]),
        "A": np.array([[1, 1],     # przepływ A
                       [1, 0]]),   # przepływ B
        "w": np.array([1.0, 1.0]),
        "xmin": np.array([10.0, 10.0]),
        "D": 2,
        "nazwy": ["A", "B"],
    }


def losowa_siec(seed):
    """Losowy graf spójny z L łączami, węzły podzielone na D grup (domen),
    przepływy między losowymi parami węzłów po najkrótszych ścieżkach."""
    rng = np.random.default_rng(seed)
    L = round(0.5 * RHO * N * (N - 1))
    # węzły 0..N-1 dzielimy na D możliwie równych grup, np. N=9, D=4 -> 3,2,2,2
    grupa_wezla = np.concatenate([[d] * len(g) for d, g in enumerate(np.array_split(range(N), D))])

    while True:  # losujemy, aż graf będzie spójny i każda domena dostanie łącze
        G = nx.gnm_random_graph(N, L, seed=int(rng.integers(1_000_000)))
        if not nx.is_connected(G):
            continue
        lacza = list(G.edges())
        # łącze między dwiema domenami przypisujemy losowo jednej z nich (nasze założenie)
        dom = np.array([grupa_wezla[rng.choice([u, v])] for u, v in lacza])
        if len(set(dom)) == D:
            break

    nr_lacza = {frozenset(e): i for i, e in enumerate(lacza)}
    R = int(rng.integers(0.5 * THETA * N * (N - 1), 1.5 * THETA * N * (N - 1) + 1))
    A = np.zeros((R, L), dtype=int)
    for r in range(R):
        s, t = rng.choice(N, size=2, replace=False)
        sciezka = nx.shortest_path(G, s, t)
        for u, v in zip(sciezka, sciezka[1:]):
            A[r, nr_lacza[frozenset((u, v))]] = 1

    siec = {
        "C": rng.uniform(*C_ZAKRES, size=L),
        "dom": dom,
        "A": A,
        "w": rng.uniform(*W_ZAKRES, size=R),
        "xmin": rng.uniform(*XMIN_ZAKRES, size=R),
        "D": D,
        "nazwy": [str(r + 1) for r in range(R)],
    }
    # założenie z artykułu (kontrola dopuszczania): minima mieszczą się na każdym łączu
    assert np.all(A.T @ siec["xmin"] <= siec["C"]), "minima nie mieszczą się na łączach"
    return siec


# ------------------------------------------------- funkcje pomocnicze
def przeplywy_domeny(siec, d):
    """Przepływy, które przechodzą przez choć jedno łącze domeny d (e^req_rd = 1)."""
    return np.flatnonzero(siec["A"][:, siec["dom"] == d].any(axis=1))


def miedzydomenowe(siec):
    """Maska przepływów przechodzących przez więcej niż jedną domenę."""
    ile = sum(siec["A"][:, siec["dom"] == d].any(axis=1) for d in range(siec["D"]))
    return ile > 1


def wyplaty(siec, x):
    """Q_d = suma w_r * phi(x_r) po przepływach domeny d."""
    return np.array([np.sum(siec["w"][f] * phi(x[f]))
                     for f in (przeplywy_domeny(siec, d) for d in range(siec["D"]))])


# ------------------------------------------------- zadanie domeny (2)
def zadanie_domeny(siec, d, xmax):
    """Kontroler domeny d maksymalizuje Q_d przy ograniczeniach:
         suma przydziałów na każdym łączu domeny <= C_l   (C~_l = C_l, nasze założenie)
         xmin_r <= x_r <= xmax_r
    Zwraca wektor przydziałów (nan dla przepływów spoza domeny)."""
    f = przeplywy_domeny(siec, d)
    lacza = np.flatnonzero(siec["dom"] == d)
    lo, hi = siec["xmin"][f], np.maximum(xmax[f], siec["xmin"][f])

    s = siec["C"][lacza].max()      # skalowanie: solver liczy na wartościach rzędu 1
    z = cp.Variable(len(f))         # z = x / s
    ograniczenia = [z >= lo / s, z <= hi / s]
    for l in lacza:
        kto = siec["A"][f, l] == 1
        if kto.any():
            ograniczenia.append(cp.sum(z[kto]) <= siec["C"][l] / s)
    if ALPHA == 1:
        cel = siec["w"][f] @ cp.log(z)
    else:
        cel = siec["w"][f] @ cp.power(z, 1 - ALPHA)
    # dokładne tolerancje: domyślne powodują, że x_max co iterację maleje o błąd solvera
    cp.Problem(cp.Maximize(cel), ograniczenia).solve(
        solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)

    x = np.clip(z.value * s, lo, hi)
    x[hi - x < 1e-6 * hi] = hi[hi - x < 1e-6 * hi]  # usuwamy błąd numeryczny solvera przy xmax
    wynik = np.full(len(siec["w"]), np.nan)
    wynik[f] = x
    return wynik


# ------------------------------------------------- Algorytm 1 (MURA)
def mura(siec, xmax_start=None, pokaz=True):
    A = siec["A"]
    multi = miedzydomenowe(siec)
    # krok 1: zamiast nieskończoności - najmniejsza pojemność na trasie (dopuszcza to Tw. 1)
    xmax = np.array([siec["C"][A[r] == 1].min() for r in range(len(A))])
    if xmax_start is not None:
        xmax[multi] = xmax_start

    for it in range(1, MAX_ITER + 1):
        # krok 3: każda domena niezależnie rozwiązuje swoje zadanie
        x = np.full(len(A), np.inf)
        for d in range(siec["D"]):
            y = zadanie_domeny(siec, d, xmax)
            f = przeplywy_domeny(siec, d)
            # krok 4: prędkość przepływu = najmniejszy przydział na trasie
            x[f] = np.minimum(x[f], y[f])

        roznica = np.max(np.abs(xmax[multi] - x[multi]), initial=0)
        if pokaz:
            print(f"  iteracja {it:3d}: max |x_max - x| = {roznica:10.4f}   "
                  f"Q = {np.round(wyplaty(siec, x), 2)}")
        if roznica <= EPS:               # krok 5: warunek stopu
            return x, it
        xmax[multi] = x[multi]           # krok 8: nowe górne ograniczenia
    print("  UWAGA: osiągnięto limit iteracji")
    return x, it


# ------------------------------------------------- sprawdzenie równowagi
def sprawdz_rownowage(siec, x):
    """Dla każdej domeny: czy zmieniając sama swoje przydziały (przy ustalonych
    przydziałach innych domen) może zwiększyć Q_d? Jeśli żadna nie może -> równowaga Nasha."""
    multi = miedzydomenowe(siec)
    Q = wyplaty(siec, x)
    ok = True
    print("\n  domena   Q_d (MURA)   najlepsza odpowiedź   zysk")
    for d in range(siec["D"]):
        # przepływy międzydomenowe i tak nie pojadą szybciej niż pozwalają inne domeny
        xmax = np.array([siec["C"][siec["A"][r] == 1].min() for r in range(len(x))])
        xmax[multi] = x[multi]
        y = zadanie_domeny(siec, d, xmax)
        f = przeplywy_domeny(siec, d)
        najlepsza = np.sum(siec["w"][f] * phi(y[f]))
        zysk = najlepsza - Q[d]
        ok &= zysk <= 1e-4 * max(1, abs(Q[d]))
        print(f"  {d + 1:6d}   {Q[d]:10.4f}   {najlepsza:19.4f}   {zysk:.1e}")
    print("  => " + ("RÓWNOWAGA NASHA: żadna domena nie zyska na zmianie"
                     if ok else "to NIE jest równowaga Nasha"))


def tabela(siec, x):
    multi = miedzydomenowe(siec)
    print("\n  przepływ  międzydomenowy   x_min        x")
    for r in range(len(x)):
        print(f"  {siec['nazwy'][r]:>8}  {'tak' if multi[r] else 'nie':>14}  "
              f"{siec['xmin'][r]:6.2f}  {x[r]:9.2f}")


# ------------------------------------------------------------- start
if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8")  # polskie znaki w konsoli Windows
    except AttributeError:
        pass

    if len(sys.argv) > 1 and sys.argv[1] == "losowy":
        seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
        siec = losowa_siec(seed)
        print(f"Losowa sieć (seed={seed}): N={N}, D={D}, L={len(siec['C'])}, "
              f"R={len(siec['w'])}, w tym {miedzydomenowe(siec).sum()} międzydomenowych")
    else:
        siec = przyklad_etap2()
        print("Przykład z Etapu 2: łącza C = [100, 40], przepływ A przez obie domeny, B tylko przez 1")

    print("\nMURA:")
    x, it = mura(siec)
    print(f"  zatrzymanie po {it} iteracjach")
    tabela(siec, x)
    sprawdz_rownowage(siec, x)

    if len(sys.argv) == 1:
        print("\nRóżne starty x_max dla przepływu A (Twierdzenie 1 -> różne równowagi):")
        for start in [40, 30, 20, 10]:
            x, _ = mura(siec, xmax_start=start, pokaz=False)
            print(f"  start {start:2d}:  A = {x[0]:5.1f}, B = {x[1]:5.1f},  "
                  f"dobrobyt SW = {np.sum(siec['w'] * phi(x)):.3f}")
