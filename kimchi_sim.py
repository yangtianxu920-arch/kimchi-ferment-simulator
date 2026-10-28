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
#      explain_growth()      tells the user which strains cannot grow
#   3. run_simulation()      runs the jar one day at a time
#   4. report_results()      prints the results and saves a CSV log
#
# How to run:
#   python kimchi_sim.py              (the program asks for the values)
#   python kimchi_sim.py 15 2.5 10    (temperature, salt %, days)

import csv
import math
import os
import sys

# Find the folder this script is in.
# This way the program works from any folder.
HERE = os.path.dirname(os.path.abspath(__file__))
STRAIN_FILE = os.path.join(HERE, "strains.csv")
LOG_FILE = os.path.join(HERE, "ferment_log.csv")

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
}

# What to ask the user for each value.
PROMPTS = {
    "temperature": "  Temperature (°C, e.g. 15): ",
    "salt": "  Salt concentration (%, e.g. 2.5): ",
    "days": "  Duration (days, e.g. 10): ",
}

# Conditions that still work but deserve a note.
LOW_SALT = 1.5
HIGH_SALT = 3.5
WARM_TEMP = 25

# At this temperature or above, heat kills the bacteria (like pasteurizing).
KILL_TEMP = 60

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

            if self.ph <= s.ph_min:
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


# Get the three conditions.
# Use the command-line values if there are any.
# Otherwise, ask the user.
def get_conditions(argv):
    # argv[0] is the script name, so 3 values means length 4.
    match len(argv):
        case 4:
            values = []
            for text in argv[1:]:
                values.append(parse_number(text))
            if None in values:
                print("Command-line values must be numbers: temperature salt days")
                return None
            return values[0], values[1], values[2]
        case 1:
            # No values given, so ask for them.
            print("Enter fermentation conditions.")
            temperature = ask_in_range("temperature")
            salt = ask_in_range("salt")
            days = ask_in_range("days")
            return temperature, salt, days
        case _:
            # Any other number of values is a mistake.
            print("Usage: python kimchi_sim.py [temperature salt days]")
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

# Run a new jar for the given number of days.
# Keep going after the batch spoils, so every day has an acid value.
# Return the daily log, the spoilage reason (or None), and the first day it spoiled (or None).
def run_simulation(strains, temperature, salt, days):
    jar = Jar(strains)
    log = [jar.snapshot(0)]
    failure = None
    spoil_day = None
    for day in range(1, days + 1):
        jar.simulate_day(temperature, salt)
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


# Print the daily table and the final result.
# Then save the daily log to a CSV file.
def report_results(strains, log, failure, spoil_day, path):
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
    else:
        print(f"RESULT: {ripeness(last['ph'])}")
    print(f"Day {last['day']}: pH {last['ph']:.2f}, acidity {last['acid']:.2f}%, "
          f"dominant strain: {last['dominant']}")

    # Save the log. The dictionary keys become the column names.
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(log[0].keys()))
        writer.writeheader()
        writer.writerows(log)
    # Print only the file name. A full path with non-English folder names
    # can crash print() on some Windows terminals.
    print(f"Daily log saved to {os.path.basename(path)}")


# Main program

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

    # Step 2: get the conditions and check them.
    conditions = get_conditions(sys.argv)
    if conditions is None:
        return
    temperature, salt, days = conditions
    errors, warnings = validate_conditions(temperature, salt, days)
    for e in errors:
        print(f"Error: {e}")
    if errors:
        return
    days = int(days)

    # Step 3: explain which strains can grow. Stop if nothing can.
    if not explain_growth(strains, temperature, salt, warnings):
        return

    # Step 4: run the jar one day at a time.
    log, failure, spoil_day = run_simulation(strains, temperature, salt, days)

    # Step 5: show and save the results.
    report_results(strains, log, failure, spoil_day, LOG_FILE)


# Only run main() when this file is run directly.
if __name__ == "__main__":
    main()
