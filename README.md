# Kimchi Ferment Simulator

A Python program that simulates microbial succession during kimchi fermentation.
Several bacterial strains share one jar, compete for space, and produce acid.
As the pH drops, acid-sensitive early strains die back and acid-tolerant
strains take over.

CS 5001, Fall 2026 · Tancy Yang

## Requirements

- Python 3.8 or newer
- No extra packages (standard library only: `csv`, `math`, `os`, `sys`)

## How to run

From inside the `kimchi_sim` folder:

```
python kimchi_sim.py
```

The program will ask for three values:

| Input | Meaning | Allowed range | Typical kimchi |
|---|---|---|---|
| Temperature | Room / fridge temperature in °C | -5 to 100 | 4 (fridge) – 20 (room) |
| Salt | Salt concentration in % | 0 to 100 | 2 – 3 |
| Days | How long to ferment | 1 to 60 (whole number) | 3 – 30 |

You can also pass them on the command line to skip the questions:

```
python kimchi_sim.py 15 2.5 7
```

### Example runs worth trying

| Command | What you should see |
|---|---|
| `python kimchi_sim.py 25 2.5 3` | Room temperature: ripe in about 2 days |
| `python kimchi_sim.py 4 2.5 25` | Fridge: ripe after about 2.5 weeks |
| `python kimchi_sim.py 15 2.5 30` | *Leuconostoc* first, then *L. sakei* takes over as it over-sours |
| `python kimchi_sim.py 30 2.5 7` | Summer heat: spoilage bacteria win the race and the batch spoils |
| `python kimchi_sim.py 50 2.5 5` | Too hot: every strain is inhibited, nothing ferments |

## Output

- A daily table printed to the screen: pH, acidity (% lactic acid), and each
  strain's population (log10 CFU/g)
- A verdict: under-fermented, ripe, over-ripe, over-fermented, or spoiled
  (with the day it spoiled)
- `ferment_log.csv`: the same daily data, saved next to the script

## Files

| File | Purpose |
|---|---|
| `kimchi_sim.py` | The program |
| `strains.csv` | One row per strain: growth rate, temperature range, salt and pH tolerance, acid yield |
| `test_kimchi_sim.py` | Unit tests |
| `ferment_log.csv` | Created after each run |

## Program structure

Two classes model the jar:

| Class | What it does |
|---|---|
| `Strain` | One kind of bacteria. Its methods `temperature_factor()`, `salt_factor()`, and `ph_factor()` say how fast it can grow; `inhibited_reason()` says why it cannot grow |
| `Jar` | One jar of kimchi: the population of each strain, the acid, and the pH. `simulate_hour()` and `simulate_day()` run it forward; `update_ph()`, `spoilage_reason()`, `dominant_strain()`, and `snapshot()` read its state |

| Function | What it does |
|---|---|
| `load_strains()` | Reads `strains.csv` into a list of `Strain` objects; skips bad rows with a warning |
| `get_conditions()` | Reads the command line, or asks the user (using `match` on the number of values) |
| `ask_in_range()` | A wrapper around `ask_number()` that asks again until the value is in range |
| `validate_conditions()` | Checks the inputs are in range; warns about unusual kimchi conditions |
| `growth_check()` / `explain_growth()` | List strains that are too cold, too hot, or too salty; stop if nothing can grow or the heat kills the bacteria (60 °C and above) |
| `run_simulation()` | Runs a new jar day by day and finds the first day it spoiled |
| `ripeness()` | Labels the final pH: under-fermented, ripe, over-ripe, or over-fermented |
| `report_results()` | Prints the table and verdict, and writes the CSV log |

## Tests

```
python test_kimchi_sim.py
```

46 `unittest` tests cover the functions and methods with valid input,
invalid input, and edge cases. The two functions that wait for typed
input (`ask_number()` and `ask_in_range()`) and `main()` are checked by
running the program by hand. The `test_data/` folder holds two small
CSV files with mistakes in them, for testing `load_strains()`.

## The model in brief

Each hour, every strain grows at

```
rate = growth_rate × temperature_factor × salt_factor × pH_factor
new population = N + rate × N × (1 − total population / capacity)
```

- **Temperature factor**: 0 outside the strain's range, rising to 1 at its optimum
- **Salt factor**: falls from 1 (no salt) to 0 at the strain's salt limit
- **pH factor**: 0 at the strain's minimum pH, 1 at one unit above it.
  Below the minimum pH the strain dies off instead of growing.
- **Competition**: all strains share one carrying capacity, so a strain that
  grows fast leaves less room for the others
- **Acid**: each growing strain makes acid. Once the pH falls below a strain's
  limit, it stops making acid and starts to die.
- **Acid → pH**: `pH = 6.0 − 3.1 × acid / (acid + 0.6)`, fitted so that 0.7%
  acidity ≈ pH 4.3 (ripe) and 1.2% ≈ pH 3.9 (over-ripe)

## Error handling

- Missing `strains.csv` → clear message, no crash
- Rows with non-numeric values or an impossible temperature range → skipped with a warning
- Non-numeric input → asks again
- Out-of-range values or a fractional number of days → listed as errors, run cancelled
- Wrong number of command-line arguments → usage message

## Known limitations

- The growth limits in `strains.csv` (temperature, salt, pH) come from
  published data; the `note` column gives the source. Growth rates, acid
  yields, and death rates are **calibrated** so the pH curves roughly match
  published kimchi data (ripe in ~2 days at 25 °C, ~10 days at 8 °C;
  pH ~3.5 after 24 days at 25 °C and ~3.8 after 30 days at 15 °C).
- Enterobacteriaceae use *E. coli* growth limits as a stand-in for the group.
- The temperature stays constant for the whole run.
- The model is deterministic: the same inputs always give the same result.
