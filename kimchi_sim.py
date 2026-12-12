# Kimchi Ferment Simulator
# CS 5001, Fall 2026 - Tancy Yang
#
# This program simulates how bacteria grow in a jar of kimchi.
# Several strains live in the same jar.
# They compete for space and produce acid.
# The acid lowers the pH.
# Low pH kills some strains and lets others take over.
#
# Two classes:
#   Strain  one kind of bacteria. It knows how temperature, salt, and pH affect it.
#   Jar     one jar of kimchi. It holds the strains, the acid, and the pH.
#
# Main functions:
#   1. load_strains()        reads strain data from strains.csv
#   2. get_conditions()      gets the temperature, salt, and days from the user
#      validate_conditions() checks the temperature, salt, and days
#      validate_switch()     checks the temperature change, if there is one
#      explain_growth()      tells the user which strains cannot grow
#   3. run_simulation()      runs the jar one day at a time
#   4. report_results()      prints the daily table and the result
#   5. save_log()            saves the daily table as a CSV file
#   6. plot_results()        saves a chart of the pH and the populations
#      show_chart()          opens the saved chart on the screen
#
# How to run:
#   python kimchi_sim.py                 (the program asks for the values)
#   python kimchi_sim.py 15 2.5 10       (temperature, salt %, days)
#   python kimchi_sim.py 25 2.5 10 2 4   (after day 2, move the jar to 4°C)
#   python kimchi_sim.py 15 2.5 10 --no-plot   (no chart this time)
#
# Every run saves the daily table as ferment_log.csv. It opens in Excel.
# Every run also makes a chart (ferment_plot.png) and opens it.

import csv
import math
import os
import sys
import webbrowser

# matplotlib draws the charts. It is not part of Python itself.
# If it is not installed, the program still runs, only without charts.
try:
    import matplotlib.pyplot as plt
except ImportError:
    plt = None

# Find the folder this script is in.
# This way the program works from any folder.
HERE = os.path.dirname(os.path.abspath(__file__))
STRAIN_FILE = os.path.join(HERE, "strains.csv")
LOG_FILE = os.path.join(HERE, "ferment_log.csv")
PLOT_FILE = os.path.join(HERE, "ferment_plot.png")

# ---- Model settings ----

# The jar can hold at most this many bacteria per gram.
# All strains share this space.
CAPACITY = 1e9

# We update the jar once per hour.
HOURS_PER_DAY = 24

# A population never drops below 1 cell per gram.
MIN_POP = 1.0

# These three numbers turn acid into pH.
# Formula: pH = PH_START - PH_DROP * acid / (acid + ACID_HALF)
# With these values, 0.7% acid gives pH 4.3 (ripe).
# 1.2% acid gives pH 3.9 (over-ripe).
PH_START = 6.0
PH_DROP = 3.1
ACID_HALF = 0.6

# Below pH 4.6, botulism bacteria cannot make toxin.
SAFE_PH = 4.6

# Ripeness by pH: ripe down to 4.0, over-ripe down to 3.6.
RIPE_PH = 4.0
OVER_RIPE_PH = 3.6

# If spoilage bacteria reach 10^7 per gram, the batch is spoiled.
SPOILAGE_LOG = 7.0

# The lowest and highest values the user may enter.
LIMITS = {
    "temperature": (-5, 100),
    "salt": (0, 100),
    "days": (1, 60),
    "switch_day": (1, 59),
    "second_temp": (-5, 100),
}

# What to ask the user for each value.
PROMPTS = {
    "temperature": "  Temperature (°C, e.g. 15): ",
    "salt": "  Salt concentration (%, e.g. 2.5): ",
    "days": "  Duration (days, e.g. 10): ",
    "switch_day": "  Move it after which day (e.g. 2): ",
    "second_temp": "  New temperature (°C, e.g. 4): ",
}

USAGE = ("Usage: python kimchi_sim.py [temperature salt days [switch_day second_temperature]] "
         "[--no-plot]")

# Conditions that still work but deserve a note.
LOW_SALT = 1.5
HIGH_SALT = 3.5
WARM_TEMP = 25

# At this temperature or above, heat kills the bacteria (like pasteurizing).
KILL_TEMP = 60

# At KILL_TEMP or above, this share of every strain dies each hour.
HEAT_DEATH_RATE = 0.9

# These columns in strains.csv must be numbers.
NUMBER_COLUMNS = ["initial_log", "growth_rate", "temp_min", "temp_opt", "temp_max",
                  "salt_max", "ph_min", "acid_yield", "death_rate"]


# 1. The Strain class

# One kind of bacteria.
# It is made from one row of strains.csv.
class Strain:
    def __init__(self, row):
        self.name = row["name"]
        self.role = row["role"]
        self.initial_log = row["initial_log"]
        self.growth_rate = row["growth_rate"]
        self.temp_min = row["temp_min"]
        self.temp_opt = row["temp_opt"]
        self.temp_max = row["temp_max"]
        self.salt_max = row["salt_max"]
        self.ph_min = row["ph_min"]
        self.acid_yield = row["acid_yield"]
        self.death_rate = row["death_rate"]

    # True if this strain spoils the kimchi.
    def is_spoilage(self):
        return self.role == "spoilage"

    # How much the temperature lets this strain grow.
    # Returns 0 outside the strain's range.
    # Returns 1 at the best temperature.
    # In between, it changes in a straight line.
    def temperature_factor(self, temp):
        if temp <= self.temp_min or temp >= self.temp_max:
            return 0.0
        if temp <= self.temp_opt:
            return (temp - self.temp_min) / (self.temp_opt - self.temp_min)
        return (self.temp_max - temp) / (self.temp_max - self.temp_opt)

    # How much the salt lets this strain grow.
    # Returns 1 with no salt.
    # Returns 0 at the strain's salt limit.
    def salt_factor(self, salt):
        return max(0.0, 1 - salt / self.salt_max)

    # How much the pH lets this strain grow.
    # Returns 0 at the strain's lowest pH.
    # Returns 1 when the pH is one unit higher than that.
    def ph_factor(self, ph):
        return min(1.0, max(0.0, ph - self.ph_min))

    # Say why this strain cannot grow at these conditions.
    # Return None if it can grow.
    def inhibited_reason(self, temperature, salt):
        if temperature <= self.temp_min:
            return f"too cold (it needs above {self.temp_min:g}°C)"
        if temperature >= self.temp_max:
            return f"too hot (it needs below {self.temp_max:g}°C)"
        if salt >= self.salt_max:
            return f"too salty (it needs below {self.salt_max:g}% salt)"
        return None


# 2. The Jar class

# One jar of kimchi.
# It holds:
#   pop  - population of each strain (cells per gram)
#   acid - acid level (% lactic acid)
#   ph   - current pH
class Jar:
    def __init__(self, strains):
        self.strains = strains
        # The CSV stores starting counts as log10, so 10 ** value gives the real count.
        self.pop = {}
        for s in strains:
            self.pop[s.name] = 10 ** s.initial_log
        self.acid = 0.0
        self.ph = PH_START

    # Run the jar forward by one hour.
    def simulate_hour(self, temperature, salt):
        # How much space is left in the jar.
        # 1 means empty. 0 means full.
        total = sum(self.pop.values())
        room_left = max(0.0, 1 - total / CAPACITY)

        new_acid = 0.0
        for s in self.strains:
            n = self.pop[s.name]

            if temperature >= KILL_TEMP:
                # Too hot. The heat kills most of the cells, and they make no acid.
                n = n * (1 - HEAT_DEATH_RATE)
            elif self.ph <= s.ph_min:
                # Too acidic. This strain dies a little.
                n = n * (1 - s.death_rate)
            else:
                # Growth speed depends on temperature, salt, and pH.
                temp_effect = s.temperature_factor(temperature)
                rate = s.growth_rate * temp_effect * s.salt_factor(salt) * s.ph_factor(self.ph)
                # Logistic growth: slow down when the jar is full.
                n = n + rate * n * room_left

                # Living cells make acid, even when they stop growing.
                # Below their lowest pH they make no more acid.
                new_acid += s.acid_yield * (n / CAPACITY) * temp_effect

            self.pop[s.name] = max(MIN_POP, n)

        # Add the new acid and update the pH.
        self.acid += new_acid
        self.update_ph()

    # Run the jar forward by one day, one hour at a time.
    def simulate_day(self, temperature, salt):
        for hour in range(HOURS_PER_DAY):
            self.simulate_hour(temperature, salt)

    # Turn the acid level into pH.
    # The first bit of acid drops the pH fast.
    # More acid has a smaller effect, because the vegetables buffer it.
    def update_ph(self):
        self.ph = PH_START - PH_DROP * self.acid / (self.acid + ACID_HALF)

    # Check if the batch is spoiled.
    # Return the reason if it is spoiled.
    # Return None if it is fine.
    def spoilage_reason(self):
        for s in self.strains:
            if s.is_spoilage():
                log_count = math.log10(self.pop[s.name])
                if log_count >= SPOILAGE_LOG:
                    return f"{s.name} reached 10^{log_count:.1f} CFU/g"
        return None

    # Find the strain with the most cells.
    def dominant_strain(self):
        best_name = None
        best_count = 0
        for name in self.pop:
            if self.pop[name] > best_count:
                best_name = name
                best_count = self.pop[name]
        # If every strain is dead, no strain is dominant.
        if best_count <= MIN_POP:
            return "none"
        return best_name

    # Make one row for the daily log.
    # Populations are saved as log10 so they are easy to read.
    def snapshot(self, day):
        row = {"day": day, "ph": round(self.ph, 3), "acid": round(self.acid, 3)}
        for s in self.strains:
            row[s.name] = round(math.log10(self.pop[s.name]), 2)
        row["dominant"] = self.dominant_strain()
        return row


# 3. Loading data

# Read strains.csv.
# Return a list of Strain objects.
# A bad row is skipped. The program does not crash.
def load_strains(path):
    strains = []
    with open(path, newline="", encoding="utf-8") as f:
        # DictReader gives each row as a dictionary.
        reader = csv.DictReader(f)

        # Make sure every column we need is there.
        missing = []
        for col in ["name", "role"] + NUMBER_COLUMNS:
            if col not in reader.fieldnames:
                missing.append(col)
        if missing:
            raise ValueError(f"strains.csv is missing columns: {', '.join(missing)}")

        # Line 1 is the header, so data starts on line 2.
        for line_no, row in enumerate(reader, start=2):
            # Turn text into numbers.
            try:
                for col in NUMBER_COLUMNS:
                    row[col] = float(row[col])
            except (ValueError, TypeError):
                print(f"Warning: line {line_no} ({row.get('name')}) has a bad number - skipped.")
                continue

            # The temperatures must be in the right order.
            if not row["temp_min"] < row["temp_opt"] < row["temp_max"]:
                print(f"Warning: line {line_no} ({row['name']}) needs temp_min < temp_opt < temp_max - skipped.")
                continue

            # salt_max is used to divide, so it cannot be 0.
            if row["salt_max"] <= 0:
                print(f"Warning: line {line_no} ({row['name']}) needs salt_max above 0 - skipped.")
                continue

            strains.append(Strain(row))
    return strains


# 4. Getting and checking the user's conditions

# Turn text into a number.
# Return None if the text is not a number.
def parse_number(text):
    try:
        value = float(text)
    except ValueError:
        return None
    # float() also accepts "nan" (not a number) and "inf" (infinity).
    # They are not real values, so we reject them too.
    if not math.isfinite(value):
        return None
    return value


# Ask the user for a number.
# Keep asking until the answer is a number.
def ask_number(prompt):
    while True:
        value = parse_number(input(prompt))
        if value is not None:
            return value
        print("  Please type a number.")


# Ask the user for one value, such as "salt".
# Keep asking until it is a number inside the allowed range.
# This is a wrapper around ask_number(). It adds a range check.
def ask_in_range(name):
    low, high = LIMITS[name]
    while True:
        value = ask_number(PROMPTS[name])
        if low <= value <= high:
            return value
        print(f"  Please enter a value between {low} and {high}.")


# Ask a yes/no question.
# Keep asking until the answer starts with y or n.
def ask_yes_no(prompt):
    while True:
        answer = input(prompt).strip().lower()
        if answer.startswith("y"):
            return True
        if answer.startswith("n"):
            return False
        print("  Please type y or n.")


# Get the conditions.
# Use the command-line values if there are any.
# Otherwise, ask the user.
# Return five values: temperature, salt, days, switch_day, second_temp.
# The last two are None if the temperature never changes.
def get_conditions(argv):
    # argv[0] is the script name, so 3 values means length 4.
    # 5 values means the temperature changes part-way.
    match len(argv):
        case 4 | 6:
            values = []
            for text in argv[1:]:
                values.append(parse_number(text))
            if None in values:
                print("Command-line values must be numbers: "
                      "temperature salt days [switch_day second_temperature]")
                return None
            if len(values) == 3:
                return values[0], values[1], values[2], None, None
            return values[0], values[1], values[2], values[3], values[4]
        case 1:
            # No values given, so ask for them.
            print("Enter fermentation conditions.")
            temperature = ask_in_range("temperature")
            salt = ask_in_range("salt")
            days = ask_in_range("days")
            switch_day = None
            second_temp = None
            if ask_yes_no("  Move the jar to another temperature later? (y/n): "):
                switch_day = ask_in_range("switch_day")
                second_temp = ask_in_range("second_temp")
            return temperature, salt, days, switch_day, second_temp
        case _:
            # Any other number of values is a mistake.
            print(USAGE)
            return None


# Check the three inputs.
# Errors stop the program.
# Warnings are only notes. The program still runs.
def validate_conditions(temperature, salt, days):
    errors = []
    warnings = []
    values = {"temperature": temperature, "salt": salt, "days": days}

    # Check each value against its allowed range.
    for name, value in values.items():
        low, high = LIMITS[name]
        if not low <= value <= high:
            errors.append(f"{name} must be between {low} and {high} (got {value:g})")

    # Days must be a whole number.
    if days != int(days):
        errors.append("days must be a whole number")

    # Only give warnings if there are no errors.
    if not errors:
        if salt < LOW_SALT:
            warnings.append(f"Salt below {LOW_SALT}% makes kimchi sour faster and turn soft.")
        if salt > HIGH_SALT:
            warnings.append(f"Salt above {HIGH_SALT}% slows the lactic acid bacteria a lot.")
        if temperature > WARM_TEMP:
            warnings.append(f"Above {WARM_TEMP}°C kimchi ferments fast and over-sours quickly.")
    return errors, warnings


# Check the temperature change.
# switch_day is the last day at the first temperature.
# Return a list of errors. The list is empty if everything is fine.
def validate_switch(days, switch_day, second_temp):
    errors = []
    # None means the temperature never changes, so there is nothing to check.
    if switch_day is None:
        return errors

    low, high = LIMITS["second_temp"]
    if not low <= second_temp <= high:
        errors.append(f"second temperature must be between {low} and {high} (got {second_temp:g})")

    if switch_day != int(switch_day):
        errors.append("switch day must be a whole number")
    elif not 1 <= switch_day < days:
        errors.append(f"switch day must be at least 1 and before the last day (got {switch_day:g})")
    return errors


# Make a list with the temperature of each day.
# Day 1 is at position 0.
# After switch_day, the jar is at second_temp.
def daily_temperatures(temperature, days, switch_day, second_temp):
    temperatures = []
    for day in range(1, days + 1):
        if switch_day is not None and day > switch_day:
            temperatures.append(second_temp)
        else:
            temperatures.append(temperature)
    return temperatures


# Describe the conditions in one short line.
# It is used as the chart title.
def describe_conditions(temperature, salt, days, switch_day, second_temp):
    if switch_day is None:
        return f"{temperature:g}°C, {salt:g}% salt, {days} days"
    return (f"{temperature:g}°C for {switch_day} day(s) then {second_temp:g}°C, "
            f"{salt:g}% salt, {days} days")


# Find which strains can grow at these conditions.
# Return a note for each strain that cannot grow, and a list of strains that can.
def growth_check(strains, temperature, salt):
    notes = []
    growing = []
    for s in strains:
        reason = s.inhibited_reason(temperature, salt)
        if reason is None:
            growing.append(s)
        else:
            notes.append(f"{s.name} is inhibited: {reason}.")
    return notes, growing


# Print the notes about these conditions.
# Return True if the kimchi can ferment, False if nothing can grow.
def explain_growth(strains, temperature, salt, warnings):
    notes, growing = growth_check(strains, temperature, salt)

    # Lactic acid bacteria (LAB) are the ones that make kimchi sour.
    lab_growing = []
    for s in growing:
        if not s.is_spoilage():
            lab_growing.append(s)

    # The general kimchi notes only make sense if LAB can grow.
    if lab_growing:
        for w in warnings:
            print(f"Note: {w}")
    for n in notes:
        print(f"Note: {n}")

    # If nothing can grow, there is nothing to simulate.
    if temperature >= KILL_TEMP:
        print(f"RESULT: At {KILL_TEMP}°C or above, heat kills the bacteria (like pasteurizing). "
              "The kimchi cannot ferment.")
        return False
    if not growing:
        if temperature <= 0:
            print("RESULT: Too cold for any strain to grow. The kimchi starts to freeze "
                  "and the bacteria stay dormant, so it cannot ferment.")
        else:
            print("RESULT: No strain can grow under these conditions, so the kimchi cannot ferment.")
        return False
    if not lab_growing:
        print("Note: No lactic acid bacteria can grow, so the kimchi will not turn sour. "
              "Only spoilage bacteria can grow.")
    return True


# 5. Running and reporting

# Run a new jar, one day for each temperature in the list.
# Use daily_temperatures() to make the list.
# Keep going after the batch spoils, so every day has an acid value.
# Return the daily log, the spoilage reason (or None), and the first day it spoiled (or None).
def run_simulation(strains, temperatures, salt):
    jar = Jar(strains)
    log = [jar.snapshot(0)]
    failure = None
    spoil_day = None
    for day in range(1, len(temperatures) + 1):
        # Day 1 is at position 0 in the list.
        jar.simulate_day(temperatures[day - 1], salt)
        log.append(jar.snapshot(day))
        if spoil_day is None:
            failure = jar.spoilage_reason()
            if failure:
                spoil_day = day
    return log, failure, spoil_day


# Describe the kimchi by its final pH.
def ripeness(ph):
    if ph > SAFE_PH:
        return f"under-fermented - pH above {SAFE_PH}, not yet safe to store"
    elif ph >= RIPE_PH:
        return "ripe - the best eating stage"
    elif ph >= OVER_RIPE_PH:
        return "over-ripe (very sour, still edible, good for stews)"
    else:
        return "over-fermented (too sour, soft texture)"


# Save the daily log to a CSV file. It opens in Excel.
# Each day is one row. The dictionary keys become the column names.
def save_log(log, path):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(log[0].keys()))
        writer.writeheader()
        writer.writerows(log)
    # Print only the file name. A full path with non-English folder names
    # can crash print() on some Windows terminals.
    print(f"Daily log saved to {os.path.basename(path)}")


# Print the daily table and the final result.
# Then save the daily log to a CSV file.
# heat_day is the first day at KILL_TEMP or above, or None if the jar was never that hot.
def report_results(strains, log, failure, spoil_day, heat_day, path):
    # Print the table header.
    # Use the first word of each strain name, cut to 10 letters, so the table fits.
    header = f"{'Day':>3}  {'pH':>4}  {'Acid%':>5}"
    for s in strains:
        short_name = s.name.split()[0][:10]
        header += f"  {short_name:>10}"
    print("\nPopulation in log10 CFU/g\n" + header)
    print("-" * len(header))

    # Print one line per day.
    for row in log:
        line = f"{row['day']:>3}  {row['ph']:>4.2f}  {row['acid']:>5.2f}"
        for s in strains:
            line += f"  {row[s.name]:>10.1f}"
        # Mark the day the batch spoiled.
        if row["day"] == spoil_day:
            line += "  <- spoiled"
        print(line)

    # Print the final result.
    last = log[-1]
    print()
    if failure:
        print(f"RESULT: SPOILED on day {spoil_day} - {failure}")
    elif heat_day is not None:
        print(f"RESULT: stopped by heat on day {heat_day} - the heat killed the bacteria "
              f"(like pasteurizing), so the pH stays at {last['ph']:.2f}")
    else:
        print(f"RESULT: {ripeness(last['ph'])}")
    print(f"Day {last['day']}: pH {last['ph']:.2f}, acidity {last['acid']:.2f}%, "
          f"dominant strain: {last['dominant']}")

    save_log(log, path)


# 6. Charts

# Take one column out of the log, as a list.
def column(log, key):
    values = []
    for row in log:
        values.append(row[key])
    return values


# Save a chart of the run.
# Top: the pH of each day. Bottom: the population of each strain.
# Return True if the chart was saved.
def plot_results(strains, log, switch_day, title, path):
    if plt is None:
        print("Note: matplotlib is not installed, so no chart was made. "
              "Install it with: pip install matplotlib")
        return False

    days = column(log, "day")
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)

    # Top chart: pH. The green band is the ripe range.
    top.plot(days, column(log, "ph"), color="black", marker="o", label="pH")
    top.axhspan(RIPE_PH, SAFE_PH, color="green", alpha=0.15, label="ripe range")
    top.set_ylabel("pH")
    top.set_title(f"Kimchi fermentation: {title}")

    # Bottom chart: one line per strain. Spoilage bacteria get a dashed line.
    for s in strains:
        if s.is_spoilage():
            style = "--"
        else:
            style = "-"
        bottom.plot(days, column(log, s.name), style, label=s.name)
    bottom.axhline(SPOILAGE_LOG, color="red", linestyle=":", label="spoilage limit")
    bottom.set_ylabel("Population (log10 CFU/g)")
    bottom.set_xlabel("Day")

    # Mark the day the temperature changed.
    if switch_day is not None:
        top.axvline(switch_day, color="gray", linestyle=":", label="temperature change")
        bottom.axvline(switch_day, color="gray", linestyle=":")

    # Put the strain names under the chart, so they do not cover the lines.
    top.legend()
    bottom.legend(fontsize="small", ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"Chart saved to {os.path.basename(path)}")
    return True


# Open the saved chart in the computer's picture viewer.
# The chart file is in the same folder as this script.
def show_chart(path):
    print("Opening the chart. The file is in the same folder as kimchi_sim.py.")
    webbrowser.open(path)


# Main program

# Take a word such as "--no-plot" out of the list of command-line words.
# Return True if it was there.
def take_flag(args, flag):
    if flag in args:
        args.remove(flag)
        return True
    return False


# Explain which strains can grow at one temperature.
# This is a wrapper around explain_growth().
# It adds a line when every strain can grow, so the user always sees an answer.
def explain_part(strains, temperature, salt, warnings):
    notes, growing = growth_check(strains, temperature, salt)
    if not notes:
        print("Note: every strain can grow.")
    return explain_growth(strains, temperature, salt, warnings)


# Get the conditions, check them, and run the jar.
# Return a dictionary with the results, or None if the jar could not run.
def run_one(strains, argv):
    # Get the conditions and check them.
    conditions = get_conditions(argv)
    if conditions is None:
        return None
    temperature, salt, days, switch_day, second_temp = conditions
    errors, warnings = validate_conditions(temperature, salt, days)
    errors += validate_switch(days, switch_day, second_temp)
    for e in errors:
        print(f"Error: {e}")
    if errors:
        return None
    days = int(days)
    if switch_day is not None:
        switch_day = int(switch_day)
    text = describe_conditions(temperature, salt, days, switch_day, second_temp)
    # The first day the jar is hot enough to kill the bacteria. None if it never is.
    heat_day = None

    # Explain which strains can grow. Stop if nothing can.
    if switch_day is None:
        can_ferment = explain_part(strains, temperature, salt, warnings)
    else:
        # Two temperatures, so explain each part.
        print(f"First {switch_day} day(s) at {temperature:g}°C:")
        first_ok = explain_part(strains, temperature, salt, warnings)
        # Heat at the start kills the bacteria. They do not come back later.
        if temperature >= KILL_TEMP:
            return None
        print(f"From day {switch_day + 1} at {second_temp:g}°C:")
        if second_temp >= KILL_TEMP:
            # The jar ferments first and is heated later, so it still runs.
            print(f"Note: At {KILL_TEMP}°C or above, heat kills the bacteria (like pasteurizing). "
                  f"Fermentation stops on day {switch_day + 1}.")
            second_ok = False
            heat_day = switch_day + 1
        else:
            second_ok = explain_part(strains, second_temp, salt, [])
        # The kimchi can ferment if it can ferment in at least one part.
        can_ferment = first_ok or second_ok
    if not can_ferment:
        return None

    # Run the jar one day at a time.
    temperatures = daily_temperatures(temperature, days, switch_day, second_temp)
    log, failure, spoil_day = run_simulation(strains, temperatures, salt)

    return {
        "text": text,
        "log": log,
        "failure": failure,
        "spoil_day": spoil_day,
        "switch_day": switch_day,
        "heat_day": heat_day,
    }


def main():
    # Step 1: load the strain data.
    try:
        strains = load_strains(STRAIN_FILE)
    except FileNotFoundError:
        print(f"Error: cannot find {STRAIN_FILE}")
        return
    except ValueError as e:
        print(f"Error: {e}")
        return
    if not strains:
        print("Error: no usable strains in strains.csv")
        return
    names = []
    for s in strains:
        names.append(s.name)
    print(f"Loaded {len(strains)} strains: {', '.join(names)}")

    # Step 2: look for the option --no-plot.
    # Copy sys.argv first, because take_flag() changes the list.
    args = list(sys.argv)
    # Every run makes a chart, unless the user says --no-plot.
    want_plot = not take_flag(args, "--no-plot")
    # Older commands said --plot to ask for a chart. It is still accepted.
    take_flag(args, "--plot")

    # Steps 3 and 4: get the conditions, check them, and run the jar.
    run = run_one(strains, args)
    if run is None:
        return

    # Step 5: show and save the results.
    report_results(strains, run["log"], run["failure"], run["spoil_day"], run["heat_day"], LOG_FILE)

    # Step 6: make a chart and open it.
    if want_plot:
        if plot_results(strains, run["log"], run["switch_day"], run["text"], PLOT_FILE):
            show_chart(PLOT_FILE)


# Only run main() when this file is run directly.
if __name__ == "__main__":
    main()
