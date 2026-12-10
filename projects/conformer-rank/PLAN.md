# Conformer rank

Jedna Python skripta koja na klasteru iz foldera s Gaussian16 .log datotekama (CREST konformeri/izomeri) uzme zadnju strukturu iz svake, izračuna G = E(SP) + Gibbsova korekcija (opt+freq), i zapiše sve strukture u jedan .xyz poredan od najniže energije.

## IN

- `rankconf.py`: samo standardna biblioteka, pokreće se s običnim `python3` (bez `module load`).
- Pokretanje: `python3 rankconf.py` u folderu s rezultatima, ili `python3 rankconf.py <folder>`.
- Čita sve `*.log` u folderu (struktura1.log … strukturaN.log, broj nije fiksan), poredane prirodno (1, 2, … 10, a ne 1, 10, 2).
- Iz svake datoteke:
  - zadnja geometrija (zadnja "Standard orientation", ako je nema onda zadnja "Input orientation"),
  - E(SP) = zadnji "SCF Done" u datoteci (single point iz `--Link1--` dijela),
  - G_corr = "Thermal correction to Gibbs Free Energy=" iz freq dijela,
  - G = E(SP) + G_corr, ΔG u kcal/mol prema najstabilnijoj (1 Eh = 627.5095 kcal/mol).
- `conformers_sorted.xyz`: sve strukture jedna iza druge, od najniže G. Komentar-linija: `struktura7  G = -1234.567890 Eh  dG = 0.00 kcal/mol`.
- `conformers_ranking.txt` i isto na ekranu: rang, ime, E_SP, G_corr, G, ΔG.
- Upozorenja u tablici:
  - posao nije završio s "Normal termination" ili ima "Error termination",
  - imaginarna frekvencija (negativna vrijednost u "Frequencies --"),
  - nedostaje SP energija, Gibbsova korekcija ili geometrija (ta datoteka se preskače i to se ispiše).

## OUT

- Boltzmannove populacije.
- Traženje duplikata (iste strukture, RMSD).
- Post-HF energije iz SP (MP2, CCSD(T)…): prva verzija uzima "SCF Done".
- Prozor/grafika i bilo što što treba `module load`.

## Sample data

5 izmišljenih, skraćenih .log datoteka u `sample/` (mala molekula, opt+freq + `--Link1--` SP), među njima:
- jedna s imaginarnom frekvencijom,
- jedna koja nije završila (bez SP dijela),
- `struktura10.log`, da se provjeri prirodni poredak.

## Done when

1. Na izmišljenim datotekama: poredak i ΔG odgovaraju ručno izračunatim vrijednostima, a upozorenja se pojave točno gdje trebaju.
2. Na klasteru, na pravom folderu: za 2–3 strukture ručno usporediš E_SP i G_corr iz .log s tablicom i slažu se.
3. `conformers_sorted.xyz` se otvori u Moldenu sa svim strukturama, poredanima po energiji.
