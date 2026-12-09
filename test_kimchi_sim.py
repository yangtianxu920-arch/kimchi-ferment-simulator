# Tests for kimchi_sim.py
# CS 5001, Fall 2026 - Tancy Yang
#
# Each test class checks one function or class.
# Tests cover valid input, invalid input, and edge cases.
# Some functions print notes while they run, so the test output
# also shows a few printed lines. That is expected.
#
# Functions that ask the user to type (ask_number, ask_in_range, ask_yes_no)
# are checked by running the program by hand.
#
# How to run:
#   python test_kimchi_sim.py

import csv
import os
import unittest

import kimchi_sim as ks

# Small CSV files made for the tests.
TEST_FOLDER = os.path.join(ks.HERE, "test_data")
BAD_ROWS_FILE = os.path.join(TEST_FOLDER, "bad_rows.csv")
MISSING_COLUMN_FILE = os.path.join(TEST_FOLDER, "missing_column.csv")
TEST_LOG_FILE = os.path.join(TEST_FOLDER, "test_log.csv")
TEST_PLOT_FILE = os.path.join(TEST_FOLDER, "test_plot.png")


# One row of strain data with simple numbers.
# Min 0°C, best 20°C, max 40°C, salt limit 10%, lowest pH 4.0.
def make_row():
    return {
        "name": "Test strain", "role": "early LAB",
        "initial_log": 3.0, "growth_rate": 0.5,
        "temp_min": 0.0, "temp_opt": 20.0, "temp_max": 40.0,
        "salt_max": 10.0, "ph_min": 4.0,
        "acid_yield": 0.03, "death_rate": 0.05,
    }


# A test strain made from make_row().
def make_strain():
    return ks.Strain(make_row())


# A jar with two strains:
#   "LAB" - a lactic acid bacterium, starts at 10^4
#   "Bad" - a spoilage bacterium, starts at 10^3, makes no acid
def make_jar():
    lab_row = make_row()
    lab_row["name"] = "LAB"
    lab_row["initial_log"] = 4.0

    bad_row = make_row()
    bad_row["name"] = "Bad"
    bad_row["role"] = "spoilage"
    bad_row["acid_yield"] = 0.0

    return ks.Jar([ks.Strain(lab_row), ks.Strain(bad_row)])


# Run the real strains and pack the results the way run_one() does.
# temperatures is a list with one temperature per day.
def make_run(label, temperatures, salt):
    strains = ks.load_strains(ks.STRAIN_FILE)
    log, failure, spoil_day = ks.run_simulation(strains, temperatures, salt)
    return {
        "label": label, "text": "test run", "log": log,
        "failure": failure, "spoil_day": spoil_day, "switch_day": None,
    }


class TestStrain(unittest.TestCase):

    def test_init_copies_values(self):
        row = make_row()
        row["name"] = "Leuconostoc"
        s = ks.Strain(row)
        self.assertEqual(s.name, "Leuconostoc")
        self.assertEqual(s.growth_rate, 0.5)

    def test_is_spoilage(self):
        row = make_row()
        row["role"] = "spoilage"
        self.assertTrue(ks.Strain(row).is_spoilage())
        self.assertFalse(make_strain().is_spoilage())

    def test_temperature_factor(self):
        s = make_strain()
        self.assertEqual(s.temperature_factor(20), 1.0)     # best temperature
        self.assertEqual(s.temperature_factor(10), 0.5)     # halfway up
        self.assertEqual(s.temperature_factor(30), 0.5)     # halfway down
        self.assertEqual(s.temperature_factor(0), 0.0)      # edge: at the minimum
        self.assertEqual(s.temperature_factor(40), 0.0)     # edge: at the maximum
        self.assertEqual(s.temperature_factor(-5), 0.0)     # too cold
        self.assertEqual(s.temperature_factor(100), 0.0)    # too hot

    def test_salt_factor(self):
        s = make_strain()
        self.assertEqual(s.salt_factor(0), 1.0)
        self.assertEqual(s.salt_factor(5), 0.5)
        self.assertEqual(s.salt_factor(10), 0.0)            # edge: at the limit
        self.assertEqual(s.salt_factor(50), 0.0)            # never below 0

    def test_ph_factor(self):
        s = make_strain()
        self.assertEqual(s.ph_factor(6.0), 1.0)             # never above 1
        self.assertAlmostEqual(s.ph_factor(4.5), 0.5)
        self.assertEqual(s.ph_factor(4.0), 0.0)             # edge: at the limit
        self.assertEqual(s.ph_factor(3.0), 0.0)             # never below 0

    def test_inhibited_reason(self):
        s = make_strain()
        self.assertIsNone(s.inhibited_reason(20, 2.5))
        self.assertIn("too cold", s.inhibited_reason(0, 2.5))
        self.assertIn("too hot", s.inhibited_reason(40, 2.5))
        self.assertIn("too salty", s.inhibited_reason(20, 10))


class TestJar(unittest.TestCase):

    def test_init(self):
        jar = make_jar()
        self.assertAlmostEqual(jar.pop["LAB"], 10 ** 4)
        self.assertEqual(jar.acid, 0.0)
        self.assertEqual(jar.ph, ks.PH_START)

    def test_simulate_hour_grows_and_makes_acid(self):
        jar = make_jar()
        jar.simulate_hour(20, 2.5)
        self.assertGreater(jar.pop["LAB"], 10 ** 4)
        self.assertGreater(jar.acid, 0.0)

    def test_simulate_hour_no_growth_when_too_hot(self):
        jar = make_jar()
        jar.simulate_hour(45, 2.5)
        self.assertAlmostEqual(jar.pop["LAB"], 10 ** 4)
        self.assertEqual(jar.acid, 0.0)

    def test_simulate_hour_dies_when_too_acidic(self):
        jar = make_jar()
        jar.ph = 3.5                                   # below ph_min 4.0
        jar.simulate_hour(20, 2.5)
        self.assertLess(jar.pop["LAB"], 10 ** 4)

    def test_population_never_below_min(self):
        jar = make_jar()
        jar.pop["LAB"] = 1.0
        jar.ph = 3.0
        jar.simulate_hour(20, 2.5)
        self.assertEqual(jar.pop["LAB"], ks.MIN_POP)

    def test_simulate_day_lowers_ph(self):
        jar = make_jar()
        for day in range(5):
            jar.simulate_day(20, 2.5)
        self.assertLess(jar.ph, ks.PH_START)

    def test_update_ph(self):
        jar = make_jar()
        jar.acid = 0.0
        jar.update_ph()
        self.assertEqual(jar.ph, 6.0)
        jar.acid = 0.6                                 # acid equal to ACID_HALF
        jar.update_ph()
        self.assertAlmostEqual(jar.ph, 6.0 - 3.1 / 2)

    def test_spoilage_reason(self):
        jar = make_jar()
        self.assertIsNone(jar.spoilage_reason())
        jar.pop["Bad"] = 10 ** 7                       # edge: exactly the limit
        self.assertIn("Bad", jar.spoilage_reason())

    def test_lab_never_counts_as_spoilage(self):
        jar = make_jar()
        jar.pop["LAB"] = 10 ** 9
        self.assertIsNone(jar.spoilage_reason())

    def test_dominant_strain(self):
        jar = make_jar()
        self.assertEqual(jar.dominant_strain(), "LAB")
        jar.pop["Bad"] = 10 ** 8
        self.assertEqual(jar.dominant_strain(), "Bad")

    def test_snapshot(self):
        jar = make_jar()
        row = jar.snapshot(0)
        self.assertEqual(row["day"], 0)
        self.assertEqual(row["ph"], 6.0)
        self.assertEqual(row["LAB"], 4.0)              # saved as log10
        self.assertEqual(row["dominant"], "LAB")


class TestLoadStrains(unittest.TestCase):

    def test_real_file(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertEqual(len(strains), 5)
        self.assertEqual(strains[0].name, "Leuconostoc mesenteroides")

    def test_missing_file(self):
        with self.assertRaises(FileNotFoundError):
            ks.load_strains("no_such_file.csv")

    def test_missing_column(self):
        with self.assertRaises(ValueError):
            ks.load_strains(MISSING_COLUMN_FILE)

    def test_bad_rows_are_skipped(self):
        # bad_rows.csv has 1 good row and 3 bad rows.
        strains = ks.load_strains(BAD_ROWS_FILE)
        self.assertEqual(len(strains), 1)
        self.assertEqual(strains[0].name, "Good")


class TestParseNumber(unittest.TestCase):

    def test_valid(self):
        self.assertEqual(ks.parse_number("2.5"), 2.5)
        self.assertEqual(ks.parse_number("-5"), -5.0)
        self.assertEqual(ks.parse_number(" 15 "), 15.0)

    def test_invalid(self):
        self.assertIsNone(ks.parse_number("abc"))
        self.assertIsNone(ks.parse_number(""))

    def test_edge_nan_and_inf(self):
        self.assertIsNone(ks.parse_number("nan"))
        self.assertIsNone(ks.parse_number("inf"))
        self.assertIsNone(ks.parse_number("1e999"))    # too big, becomes inf


class TestGetConditions(unittest.TestCase):

    def test_command_line(self):
        result = ks.get_conditions(["kimchi_sim.py", "15", "2.5", "10"])
        self.assertEqual(result, (15.0, 2.5, 10.0, None, None))

    def test_command_line_with_temperature_change(self):
        result = ks.get_conditions(["kimchi_sim.py", "25", "2.5", "10", "2", "4"])
        self.assertEqual(result, (25.0, 2.5, 10.0, 2.0, 4.0))

    def test_only_one_extra_value(self):
        # A switch day without a second temperature is a mistake.
        result = ks.get_conditions(["kimchi_sim.py", "25", "2.5", "10", "2"])
        self.assertIsNone(result)

    def test_command_line_not_numbers(self):
        result = ks.get_conditions(["kimchi_sim.py", "abc", "2.5", "10"])
        self.assertIsNone(result)

    def test_wrong_number_of_values(self):
        result = ks.get_conditions(["kimchi_sim.py", "15", "2.5"])
        self.assertIsNone(result)


class TestValidateConditions(unittest.TestCase):

    def test_valid(self):
        errors, warnings = ks.validate_conditions(15, 2.5, 10)
        self.assertEqual(errors, [])
        self.assertEqual(warnings, [])

    def test_out_of_range(self):
        errors, warnings = ks.validate_conditions(101, -1, 61)
        self.assertEqual(len(errors), 3)

    def test_days_not_whole(self):
        errors, warnings = ks.validate_conditions(15, 2.5, 2.5)
        self.assertIn("days must be a whole number", errors)

    def test_edge_limits_are_valid(self):
        errors, warnings = ks.validate_conditions(-5, 0, 1)
        self.assertEqual(errors, [])
        errors, warnings = ks.validate_conditions(100, 100, 60)
        self.assertEqual(errors, [])

    def test_warnings(self):
        errors, warnings = ks.validate_conditions(30, 1.0, 5)
        self.assertEqual(len(warnings), 2)             # low salt and warm


class TestValidateSwitch(unittest.TestCase):

    def test_no_change(self):
        self.assertEqual(ks.validate_switch(10, None, None), [])

    def test_valid(self):
        self.assertEqual(ks.validate_switch(10, 2, 4), [])

    def test_edge_switch_days(self):
        self.assertEqual(ks.validate_switch(10, 1, 4), [])       # first day is fine
        self.assertEqual(ks.validate_switch(10, 9, 4), [])       # day before the last is fine
        self.assertEqual(len(ks.validate_switch(10, 10, 4)), 1)  # last day is too late
        self.assertEqual(len(ks.validate_switch(10, 0, 4)), 1)   # day 0 is too early
        self.assertEqual(len(ks.validate_switch(1, 1, 4)), 1)    # a 1-day run cannot change

    def test_switch_day_not_whole(self):
        errors = ks.validate_switch(10, 2.5, 4)
        self.assertIn("switch day must be a whole number", errors)

    def test_second_temperature_out_of_range(self):
        self.assertEqual(len(ks.validate_switch(10, 2, 200)), 1)
        self.assertEqual(len(ks.validate_switch(10, 2, -6)), 1)


class TestDailyTemperatures(unittest.TestCase):

    def test_no_change(self):
        self.assertEqual(ks.daily_temperatures(15, 3, None, None), [15, 15, 15])

    def test_change_after_day_2(self):
        result = ks.daily_temperatures(25, 5, 2, 4)
        self.assertEqual(result, [25, 25, 4, 4, 4])

    def test_edge_change_after_day_1(self):
        self.assertEqual(ks.daily_temperatures(25, 3, 1, 4), [25, 4, 4])


class TestDescribeConditions(unittest.TestCase):

    def test_one_temperature(self):
        text = ks.describe_conditions(15, 2.5, 10, None, None)
        self.assertEqual(text, "15°C, 2.5% salt, 10 days")

    def test_two_temperatures(self):
        text = ks.describe_conditions(25, 2.5, 10, 2, 4)
        self.assertIn("25°C for 2 day(s) then 4°C", text)


class TestGrowthCheck(unittest.TestCase):

    def test_all_can_grow(self):
        notes, growing = ks.growth_check([make_strain()], 20, 2.5)
        self.assertEqual(notes, [])
        self.assertEqual(len(growing), 1)

    def test_none_can_grow(self):
        notes, growing = ks.growth_check([make_strain()], 50, 2.5)
        self.assertEqual(len(notes), 1)
        self.assertEqual(growing, [])


class TestExplainGrowth(unittest.TestCase):

    def test_normal_kimchi_can_ferment(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertTrue(ks.explain_growth(strains, 20, 2.5, []))

    def test_heat_kills(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertFalse(ks.explain_growth(strains, 100, 2.5, []))

    def test_too_cold(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertFalse(ks.explain_growth(strains, -5, 2.5, []))

    def test_too_salty(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertFalse(ks.explain_growth(strains, 20, 30, []))

    def test_only_spoilage_can_grow(self):
        # At 43°C only the spoilage bacteria can grow, so it still runs.
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertTrue(ks.explain_growth(strains, 43, 2.5, []))


class TestRunSimulation(unittest.TestCase):

    def test_log_has_every_day(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        log, failure, spoil_day = ks.run_simulation(strains, [20] * 10, 2.5)
        self.assertEqual(len(log), 11)                 # day 0 to day 10

    def test_room_temperature_is_ripe(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        log, failure, spoil_day = ks.run_simulation(strains, [25] * 3, 2.5)
        self.assertIsNone(failure)
        self.assertTrue(ks.ripeness(log[-1]["ph"]).startswith("ripe"))

    def test_summer_heat_spoils_on_day_2(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        log, failure, spoil_day = ks.run_simulation(strains, [30] * 7, 2.5)
        self.assertEqual(spoil_day, 2)
        self.assertEqual(len(log), 8)                  # keeps going after spoiling

    def test_edge_one_day(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        log, failure, spoil_day = ks.run_simulation(strains, [15], 2.5)
        self.assertEqual(len(log), 2)


    def test_moving_to_the_fridge_slows_souring(self):
        # 2 days at 25°C then the fridge, against 10 days at 25°C.
        strains = ks.load_strains(ks.STRAIN_FILE)
        moved = ks.daily_temperatures(25, 10, 2, 4)
        log_moved, failure, spoil_day = ks.run_simulation(strains, moved, 2.5)
        log_warm, failure, spoil_day = ks.run_simulation(strains, [25] * 10, 2.5)
        # The first 2 days are the same.
        self.assertEqual(log_moved[2]["ph"], log_warm[2]["ph"])
        # After that the fridge jar stays less sour.
        self.assertGreater(log_moved[-1]["ph"], log_warm[-1]["ph"])
        self.assertTrue(ks.ripeness(log_moved[-1]["ph"]).startswith("ripe"))

    def test_edge_no_days(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        log, failure, spoil_day = ks.run_simulation(strains, [], 2.5)
        self.assertEqual(len(log), 1)                  # only day 0


class TestRipeness(unittest.TestCase):

    def test_each_stage(self):
        self.assertTrue(ks.ripeness(5.5).startswith("under-fermented"))
        self.assertTrue(ks.ripeness(4.3).startswith("ripe"))
        self.assertTrue(ks.ripeness(3.8).startswith("over-ripe"))
        self.assertTrue(ks.ripeness(3.4).startswith("over-fermented"))

    def test_edges(self):
        self.assertTrue(ks.ripeness(4.6).startswith("ripe"))           # 4.6 is not above 4.6
        self.assertTrue(ks.ripeness(4.0).startswith("ripe"))
        self.assertTrue(ks.ripeness(3.6).startswith("over-ripe"))
        self.assertTrue(ks.ripeness(3.59).startswith("over-fermented"))


class TestReportResults(unittest.TestCase):

    def test_saves_log(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        log, failure, spoil_day = ks.run_simulation(strains, [25] * 3, 2.5)
        ks.report_results(strains, log, failure, spoil_day, TEST_LOG_FILE)

        # Read the saved file back.
        with open(TEST_LOG_FILE, newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        os.remove(TEST_LOG_FILE)

        self.assertEqual(len(rows), 4)                 # day 0 to day 3
        self.assertEqual(rows[0]["day"], "0")
        self.assertIn("dominant", rows[0])


class TestRipeDay(unittest.TestCase):

    def test_first_safe_day(self):
        log = [{"day": 0, "ph": 6.0}, {"day": 1, "ph": 5.0},
               {"day": 2, "ph": 4.5}, {"day": 3, "ph": 4.2}]
        self.assertEqual(ks.ripe_day(log), 2)

    def test_never_safe(self):
        log = [{"day": 0, "ph": 6.0}, {"day": 1, "ph": 5.0}]
        self.assertIsNone(ks.ripe_day(log))

    def test_edge_exactly_safe_ph(self):
        log = [{"day": 0, "ph": 6.0}, {"day": 1, "ph": 4.6}]
        self.assertEqual(ks.ripe_day(log), 1)


class TestComparison(unittest.TestCase):

    def test_spoiled_run_loses(self):
        good = make_run("A", [15] * 7, 2.5)
        spoiled = make_run("B", [30] * 7, 2.5)
        self.assertIn("A is the safer choice", ks.comparison_verdict(good, spoiled))

    def test_spoiled_run_loses_other_way_round(self):
        spoiled = make_run("A", [30] * 7, 2.5)
        good = make_run("B", [15] * 7, 2.5)
        self.assertIn("B is the safer choice", ks.comparison_verdict(spoiled, good))

    def test_both_spoiled(self):
        run_a = make_run("A", [30] * 7, 2.5)
        run_b = make_run("B", [30] * 7, 2.5)
        self.assertEqual(ks.comparison_verdict(run_a, run_b), "Both batches spoiled.")

    def test_warmer_jar_is_sooner(self):
        warm = make_run("A", [25] * 10, 2.5)
        cool = make_run("B", [10] * 10, 2.5)
        self.assertIn("sooner than B", ks.comparison_verdict(warm, cool))

    def test_same_conditions(self):
        run_a = make_run("A", [15] * 10, 2.5)
        run_b = make_run("B", [15] * 10, 2.5)
        self.assertIn("Both reached a safe pH", ks.comparison_verdict(run_a, run_b))

    def test_neither_is_safe_yet(self):
        run_a = make_run("A", [4] * 2, 2.5)
        run_b = make_run("B", [4] * 2, 2.5)
        self.assertIn("Neither", ks.comparison_verdict(run_a, run_b))

    def test_table_cell(self):
        log = [{"ph": 6.0}, {"ph": 4.456}]
        self.assertEqual(ks.table_cell(log, 1, "ph", 5), " 4.46")
        self.assertEqual(ks.table_cell(log, 5, "ph", 5), "     ")   # no such day

    def test_report_with_different_lengths(self):
        # A has 3 days and B has 6. The table must not crash.
        run_a = make_run("A", [25] * 3, 2.5)
        run_b = make_run("B", [15] * 6, 2.5)
        ks.report_comparison(run_a, run_b)


class TestPlots(unittest.TestCase):

    def test_column(self):
        log = [{"day": 0, "ph": 6.0}, {"day": 1, "ph": 5.5}]
        self.assertEqual(ks.column(log, "ph"), [6.0, 5.5])
        self.assertEqual(ks.column([], "ph"), [])

    @unittest.skipIf(ks.plt is None, "matplotlib is not installed")
    def test_plot_results_saves_file(self):
        run = make_run("", ks.daily_temperatures(25, 6, 2, 4), 2.5)
        strains = ks.load_strains(ks.STRAIN_FILE)
        saved = ks.plot_results(strains, run["log"], 2, "test", TEST_PLOT_FILE)
        self.assertTrue(saved)
        self.assertTrue(os.path.exists(TEST_PLOT_FILE))
        os.remove(TEST_PLOT_FILE)

    @unittest.skipIf(ks.plt is None, "matplotlib is not installed")
    def test_plot_comparison_saves_file(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        run_a = make_run("A", [15] * 5, 2.5)
        run_b = make_run("B", [30] * 3, 2.5)
        saved = ks.plot_comparison(strains, run_a, run_b, TEST_PLOT_FILE)
        self.assertTrue(saved)
        self.assertTrue(os.path.exists(TEST_PLOT_FILE))
        os.remove(TEST_PLOT_FILE)

    def test_no_matplotlib_does_not_crash(self):
        # Pretend matplotlib is missing, then put it back.
        real_plt = ks.plt
        ks.plt = None
        run = make_run("", [25] * 3, 2.5)
        strains = ks.load_strains(ks.STRAIN_FILE)
        saved = ks.plot_results(strains, run["log"], None, "test", TEST_PLOT_FILE)
        saved_two = ks.plot_comparison(strains, run, run, TEST_PLOT_FILE)
        ks.plt = real_plt
        self.assertFalse(saved)
        self.assertFalse(saved_two)
        self.assertFalse(os.path.exists(TEST_PLOT_FILE))


class TestTakeFlag(unittest.TestCase):

    def test_flag_is_there(self):
        args = ["kimchi_sim.py", "15", "--plot", "2.5", "10"]
        self.assertTrue(ks.take_flag(args, "--plot"))
        self.assertEqual(args, ["kimchi_sim.py", "15", "2.5", "10"])

    def test_flag_is_not_there(self):
        args = ["kimchi_sim.py", "15", "2.5", "10"]
        self.assertFalse(ks.take_flag(args, "--plot"))
        self.assertEqual(len(args), 4)


class TestRunOne(unittest.TestCase):

    def test_normal_run(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        run = ks.run_one(strains, ["kimchi_sim.py", "15", "2.5", "5"], "")
        self.assertEqual(len(run["log"]), 6)
        self.assertIsNone(run["switch_day"])

    def test_run_with_temperature_change(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        run = ks.run_one(strains, ["kimchi_sim.py", "25", "2.5", "6", "2", "4"], "A")
        self.assertEqual(run["switch_day"], 2)
        self.assertEqual(run["label"], "A")

    def test_bad_values_give_none(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertIsNone(ks.run_one(strains, ["kimchi_sim.py", "500", "2.5", "5"], ""))
        self.assertIsNone(ks.run_one(strains, ["kimchi_sim.py", "25", "2.5", "5", "9", "4"], ""))

    def test_heat_at_the_start_gives_none(self):
        # 70°C kills the bacteria, so cooling down later does not help.
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertIsNone(ks.run_one(strains, ["kimchi_sim.py", "70", "2.5", "5", "1", "20"], ""))

    def test_cold_start_then_warm_still_runs(self):
        # Nothing grows at -5°C, but the jar ferments after it warms up.
        strains = ks.load_strains(ks.STRAIN_FILE)
        run = ks.run_one(strains, ["kimchi_sim.py", "-5", "2.5", "6", "2", "20"], "")
        self.assertLess(run["log"][-1]["ph"], ks.PH_START)


if __name__ == "__main__":
    # exit=False lets us print our own summary after unittest's report.
    program = unittest.main(verbosity=2, exit=False)
    result = program.result
    if result.wasSuccessful():
        print(f"PASS: all {result.testsRun} tests passed")
    else:
        print("FAIL: some tests did not pass")
