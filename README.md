# Kimchi Ferment Simulator

Type a temperature, a salt level, and a number of days. The program tells
you how the kimchi turns out: ripe, too sour, or spoiled. It follows five
kinds of bacteria in one jar, hour by hour, as they grow, make acid, and
push each other out.

CS 5001, Fall 2026 · Tancy Yang

## Before you start

- Python 3.10 or newer
- For the chart: `pip install matplotlib`
  (without it the program still runs, it only skips the chart)

## How to run

Open a terminal in the `kimchi_sim` folder.

| You want to | Type |
|---|---|
| Answer questions one by one | `python kimchi_sim.py` |
| Run one jar: 15 °C, 2.5% salt, 10 days | `python kimchi_sim.py 15 2.5 10` |
| Move the jar to the fridge (4 °C) after day 2 | `python kimchi_sim.py 25 2.5 10 2 4` |
| Skip the chart | add `--no-plot` at the end |

The five values in the third line mean: 25 °C, 2.5% salt, 10 days, and
after day 2 the jar moves to 4 °C.

| Value | Allowed | Typical kimchi |
|---|---|---|
| Temperature (°C) | -5 to 100 | 4 (fridge) to 20 (room) |
| Salt (%) | 0 to 100 | 2 to 3 |
| Days | 1 to 60, a whole number | 3 to 30 |

## What happens when you run it

```mermaid
flowchart TD
    A[Start] --> B[Read strains.csv]
    B --> C{Values typed<br>after the file name?}
    C -- no --> D[Ask for temperature,<br>salt, and days]
    C -- yes --> E[Read them]
    D --> F{Values allowed?}
    E --> F
    F -- no --> G[Print the errors and stop]
    F -- yes --> H{Can any strain grow?}
    H -- no --> I[Say why and stop]
    H -- yes --> J[Run the jar, one day at a time]
    J --> L[Print the daily table<br>and the result]
    L --> N[Save the table as ferment_log.csv]
    N --> O[Save the chart and open it]
```

## What you get

| Where | What |
|---|---|
| On the screen | A table with the pH, the acidity, and each strain for every day, then the result |
| `ferment_log.csv` | The same table, saved as a file. It opens in Excel |
| `ferment_plot.png` | The chart. It opens by itself after the run |

The result is one of: under-fermented, ripe, over-ripe, over-fermented,
or spoiled (with the day it spoiled). Both files are saved in the same
folder as `kimchi_sim.py`, and each run replaces the old ones.

## Runs worth trying

| Type | You should see |
|---|---|
| `python kimchi_sim.py 25 2.5 3` | Room temperature: ripe in about 2 days |
| `python kimchi_sim.py 4 2.5 25` | Fridge: ripe after about 2.5 weeks |
| `python kimchi_sim.py 30 2.5 7` | Summer heat: spoiled on day 2 |
| `python kimchi_sim.py 50 2.5 5` | Too hot: nothing can grow |
| `python kimchi_sim.py 25 2.5 10 2 4` | Two warm days, then the fridge: it stays ripe |
| `python kimchi_sim.py 25 2.5 10 2 100` | Two warm days, then boiling water: the heat kills the bacteria and fermentation stops |
| `python kimchi_sim.py 25 2.5 10` | Left out for 10 days: too sour |

## If something goes wrong

The program does not crash on bad input. It tells you what to fix.

| You see | What it means |
|---|---|
| `Please type a number.` | The answer was not a number. Type it again |
| `Error: ... must be between ...` | A value is out of range. Nothing is run |
| `Error: switch day must be ...` | The jar can only be moved from day 1 to the day before the last |
| `Usage: ...` | The wrong number of values. Type 3 values, or 5 with a temperature change |
| `Note: matplotlib is not installed` | Run `pip install matplotlib` to get the chart |
| `Error: cannot find ... strains.csv` | Keep `strains.csv` in the same folder as `kimchi_sim.py` |

## Files

| File | What it is |
|---|---|
| `kimchi_sim.py` | The program |
| `strains.csv` | The data for the five strains. You can edit it |
| `test_kimchi_sim.py` | 75 tests. Run them with `python test_kimchi_sim.py` |
| `test_data/` | Two small broken CSV files used by the tests |

## Limits of the model

- Growth limits come from published data (see the `note` column in
  `strains.csv`). Growth rates are tuned so the pH roughly matches
  published kimchi data.
- The temperature can change only once in a run.
- The same inputs always give the same result.
