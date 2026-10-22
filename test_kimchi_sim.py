# Tests for kimchi_sim.py
# CS 5001, Fall 2026 - Tancy Yang
#
# Each test class checks one function or class.
# Tests cover valid input, invalid input, and edge cases.
#
# How to run:
#   python test_kimchi_sim.py

import csv
import io
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

import kimchi_sim as ks


# Make a test strain. Any value can be changed with a keyword.
def make_strain(**changes):
    row = {
        "name": "Test strain", "role": "early LAB",
        "initial_log": 3.0, "growth_rate": 0.5,
        "temp_min": 0.0, "temp_opt": 20.0, "temp_max": 40.0,
        "salt_max": 10.0, "ph_min": 4.0,
        "acid_yield": 0.03, "death_rate": 0.05,
    }
    for key in changes:
        row[key] = changes[key]
    return ks.Strain(row)


# Run a function and hide what it prints.
# Return what it printed as text.
def run_quietly(func, *args):
    buffer = io.StringIO()
    with redirect_stdout(buffer):
        result = func(*args)
    return result, buffer.getvalue()


# Write a CSV file in a temporary folder and return its path.
def write_csv(folder, text):
    path = os.path.join(folder, "test_strains.csv")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


HEADER = ("name,role,initial_log,growth_rate,temp_min,temp_opt,temp_max,"
          "salt_max,ph_min,acid_yield,death_rate,note\n")
GOOD_ROW = "Good,early LAB,3,0.5,0,20,40,10,4,0.03,0.05,ok\n"


class TestStrain(unittest.TestCase):

    def test_init_copies_values(self):
        s = make_strain(name="Leuconostoc", growth_rate=0.7)
        self.assertEqual(s.name, "Leuconostoc")
        self.assertEqual(s.growth_rate, 0.7)

    def test_is_spoilage(self):
        self.assertTrue(make_strain(role="spoilage").is_spoilage())
        self.assertFalse(make_strain(role="early LAB").is_spoilage())

    def test_temperature_factor(self):
        s = make_strain()                              # min 0, best 20, max 40
        self.assertEqual(s.temperature_factor(20), 1.0)     # best temperature
        self.assertEqual(s.temperature_factor(10), 0.5)     # halfway up
        self.assertEqual(s.temperature_factor(30), 0.5)     # halfway down
        self.assertEqual(s.temperature_factor(0), 0.0)      # edge: at the minimum
        self.assertEqual(s.temperature_factor(40), 0.0)     # edge: at the maximum
        self.assertEqual(s.temperature_factor(-5), 0.0)     # too cold
        self.assertEqual(s.temperature_factor(100), 0.0)    # too hot

    def test_salt_factor(self):
        s = make_strain()                              # salt_max 10
        self.assertEqual(s.salt_factor(0), 1.0)
        self.assertEqual(s.salt_factor(5), 0.5)
        self.assertEqual(s.salt_factor(10), 0.0)            # edge: at the limit
        self.assertEqual(s.salt_factor(50), 0.0)            # never below 0

    def test_ph_factor(self):
        s = make_strain()                              # ph_min 4.0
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

    def setUp(self):
        self.lab = make_strain(name="LAB", initial_log=4.0)
        self.bad = make_strain(name="Bad", role="spoilage", initial_log=3.0, acid_yield=0.0)
        self.jar = ks.Jar([self.lab, self.bad])

    def test_init(self):
        self.assertAlmostEqual(self.jar.pop["LAB"], 10 ** 4)
        self.assertEqual(self.jar.acid, 0.0)
        self.assertEqual(self.jar.ph, ks.PH_START)

    def test_simulate_hour_grows_and_makes_acid(self):
        self.jar.simulate_hour(20, 2.5)
        self.assertGreater(self.jar.pop["LAB"], 10 ** 4)
        self.assertGreater(self.jar.acid, 0.0)

    def test_simulate_hour_no_growth_when_too_hot(self):
        self.jar.simulate_hour(45, 2.5)
        self.assertAlmostEqual(self.jar.pop["LAB"], 10 ** 4)
        self.assertEqual(self.jar.acid, 0.0)

    def test_simulate_hour_dies_when_too_acidic(self):
        self.jar.ph = 3.5                              # below ph_min 4.0
        self.jar.simulate_hour(20, 2.5)
        self.assertLess(self.jar.pop["LAB"], 10 ** 4)

    def test_population_never_below_min(self):
        self.jar.pop["LAB"] = 1.0
        self.jar.ph = 3.0
        self.jar.acid = 5.0
        self.jar.simulate_hour(20, 2.5)
        self.assertEqual(self.jar.pop["LAB"], ks.MIN_POP)

    def test_simulate_day_lowers_ph(self):
        for day in range(5):
            self.jar.simulate_day(20, 2.5)
        self.assertLess(self.jar.ph, ks.PH_START)

    def test_update_ph(self):
        self.jar.acid = 0.0
        self.jar.update_ph()
        self.assertEqual(self.jar.ph, 6.0)
        self.jar.acid = 0.6                            # acid equal to ACID_HALF
        self.jar.update_ph()
        self.assertAlmostEqual(self.jar.ph, 6.0 - 3.1 / 2)

    def test_spoilage_reason(self):
        self.assertIsNone(self.jar.spoilage_reason())
        self.jar.pop["Bad"] = 10 ** 7                  # edge: exactly the limit
        self.assertIn("Bad", self.jar.spoilage_reason())

    def test_lab_never_counts_as_spoilage(self):
        self.jar.pop["LAB"] = 10 ** 9
        self.assertIsNone(self.jar.spoilage_reason())

    def test_dominant_strain(self):
        self.assertEqual(self.jar.dominant_strain(), "LAB")
        self.jar.pop["Bad"] = 10 ** 8
        self.assertEqual(self.jar.dominant_strain(), "Bad")

    def test_snapshot(self):
        row = self.jar.snapshot(0)
        self.assertEqual(row["day"], 0)
        self.assertEqual(row["ph"], 6.0)
        self.assertEqual(row["LAB"], 4.0)              # saved as log10
        self.assertEqual(row["dominant"], "LAB")


class TestLoadStrains(unittest.TestCase):

    def test_real_file(self):
        strains = ks.load_strains(ks.STRAIN_FILE)
        self.assertEqual(len(strains), 5)
        self.assertIsInstance(strains[0], ks.Strain)

    def test_missing_file(self):
        with self.assertRaises(FileNotFoundError):
            ks.load_strains("no_such_file.csv")

    def test_missing_column(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write_csv(folder, "name,role\nA,early LAB\n")
            with self.assertRaises(ValueError):
                ks.load_strains(path)

    def test_bad_rows_are_skipped(self):
        bad_number = "BadNumber,early LAB,abc,0.5,0,20,40,10,4,0.03,0.05,x\n"
        bad_order = "BadOrder,early LAB,3,0.5,30,20,40,10,4,0.03,0.05,x\n"
        zero_salt = "ZeroSalt,early LAB,3,0.5,0,20,40,0,4,0.03,0.05,x\n"
        with tempfile.TemporaryDirectory() as folder:
            path = write_csv(folder, HEADER + GOOD_ROW + bad_number + bad_order + zero_salt)
            strains, printed = run_quietly(ks.load_strains, path)
        self.assertEqual(len(strains), 1)
        self.assertEqual(strains[0].name, "Good")
        self.assertEqual(printed.count("Warning"), 3)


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
        self.assertIsNone(ks.parse_number("-inf"))
        self.assertIsNone(ks.parse_number("1e999"))    # too big, becomes inf


class TestAskNumber(unittest.TestCase):

    def test_asks_again_until_number(self):
        with patch("builtins.input", side_effect=["abc", "nan", "7"]):
            value, printed = run_quietly(ks.ask_number, "? ")
        self.assertEqual(value, 7.0)
        self.assertEqual(printed.count("Please type a number"), 2)


class TestAskInRange(unittest.TestCase):

    def test_asks_again_until_in_range(self):
        with patch("builtins.input", side_effect=["200", "-10", "25"]):
            value, printed = run_quietly(ks.ask_in_range, "temperature", "? ")
        self.assertEqual(value, 25.0)
        self.assertEqual(printed.count("between"), 2)

    def test_edge_values_are_accepted(self):
        with patch("builtins.input", side_effect=["-5"]):
            value, printed = run_quietly(ks.ask_in_range, "temperature", "? ")
        self.assertEqual(value, -5.0)


class TestGetConditions(unittest.TestCase):

    def test_command_line(self):
        self.assertEqual(ks.get_conditions(["kimchi_sim.py", "15", "2.5", "10"]), (15.0, 2.5, 10.0))

    def test_command_line_not_numbers(self):
        result, printed = run_quietly(ks.get_conditions, ["kimchi_sim.py", "abc", "2.5", "10"])
        self.assertIsNone(result)

    def test_wrong_number_of_values(self):
        result, printed = run_quietly(ks.get_conditions, ["kimchi_sim.py", "15", "2.5"])
        self.assertIsNone(result)
        self.assertIn("Usage", printed)

    def test_asks_when_no_values(self):
        with patch("builtins.input", side_effect=["15", "2.5", "10"]):
            result, printed = run_quietly(ks.get_conditions, ["kimchi_sim.py"])
        self.assertEqual(result, (15.0, 2.5, 10.0))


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
        self.assertEqual(ks.validate_conditions(-5, 0, 1)[0], [])
        self.assertEqual(ks.validate_conditions(100, 100, 60)[0], [])

    def test_warnings(self):
        errors, warnings = ks.validate_conditions(30, 1.0, 5)
        self.assertEqual(len(warnings), 2)             # low salt and warm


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

    def setUp(self):
        self.strains = ks.load_strains(ks.STRAIN_FILE)

    def test_normal_kimchi_can_ferment(self):
        ok, printed = run_quietly(ks.explain_growth, self.strains, 20, 2.5, [])
        self.assertTrue(ok)

    def test_heat_kills(self):
        ok, printed = run_quietly(ks.explain_growth, self.strains, 100, 2.5, [])
        self.assertFalse(ok)
        self.assertIn("heat kills", printed)

    def test_too_cold(self):
        ok, printed = run_quietly(ks.explain_growth, self.strains, -5, 2.5, [])
        self.assertFalse(ok)
        self.assertIn("freeze", printed)

    def test_too_salty(self):
        ok, printed = run_quietly(ks.explain_growth, self.strains, 20, 30, [])
        self.assertFalse(ok)

    def test_only_spoilage_can_grow(self):
        ok, printed = run_quietly(ks.explain_growth, self.strains, 43, 2.5, [])
        self.assertTrue(ok)
        self.assertIn("No lactic acid bacteria", printed)


class TestRunSimulation(unittest.TestCase):

    def setUp(self):
        self.strains = ks.load_strains(ks.STRAIN_FILE)

    def test_log_has_every_day(self):
        log, failure, spoil_day = ks.run_simulation(self.strains, 20, 2.5, 10)
        self.assertEqual(len(log), 11)                 # day 0 to day 10

    def test_room_temperature_is_ripe(self):
        log, failure, spoil_day = ks.run_simulation(self.strains, 25, 2.5, 3)
        self.assertIsNone(failure)
        self.assertTrue(ks.ripeness(log[-1]["ph"]).startswith("ripe"))

    def test_summer_heat_spoils_on_day_2(self):
        log, failure, spoil_day = ks.run_simulation(self.strains, 30, 2.5, 7)
        self.assertEqual(spoil_day, 2)
        self.assertEqual(len(log), 8)                  # keeps going after spoiling

    def test_edge_one_day(self):
        log, failure, spoil_day = ks.run_simulation(self.strains, 15, 2.5, 1)
        self.assertEqual(len(log), 2)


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

    def setUp(self):
        self.strains = ks.load_strains(ks.STRAIN_FILE)

    def test_prints_and_saves(self):
        log, failure, spoil_day = ks.run_simulation(self.strains, 25, 2.5, 3)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "log.csv")
            result, printed = run_quietly(ks.report_results, self.strains, log, failure, spoil_day, path)
            with open(path, newline="", encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
        self.assertIn("RESULT: ripe", printed)
        self.assertEqual(len(rows), 4)                 # day 0 to day 3
        self.assertIn("dominant", rows[0])

    def test_marks_spoiled_day(self):
        log, failure, spoil_day = ks.run_simulation(self.strains, 30, 2.5, 7)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "log.csv")
            result, printed = run_quietly(ks.report_results, self.strains, log, failure, spoil_day, path)
        self.assertIn("SPOILED on day 2", printed)
        self.assertIn("<- spoiled", printed)


class TestMain(unittest.TestCase):

    def run_main(self, argv):
        with tempfile.TemporaryDirectory() as folder:
            with patch("sys.argv", argv), patch("kimchi_sim.LOG_FILE", os.path.join(folder, "log.csv")):
                result, printed = run_quietly(ks.main)
        return printed

    def test_valid_run(self):
        self.assertIn("RESULT: ripe", self.run_main(["kimchi_sim.py", "25", "2.5", "3"]))

    def test_invalid_input(self):
        printed = self.run_main(["kimchi_sim.py", "abc", "2.5", "3"])
        self.assertIn("must be numbers", printed)
        self.assertNotIn("RESULT", printed)

    def test_out_of_range(self):
        self.assertIn("Error: temperature", self.run_main(["kimchi_sim.py", "101", "2.5", "3"]))

    def test_nothing_can_grow(self):
        self.assertIn("cannot ferment", self.run_main(["kimchi_sim.py", "50", "2.5", "5"]))

    def test_missing_strain_file(self):
        with patch("kimchi_sim.STRAIN_FILE", "no_such_file.csv"):
            self.assertIn("cannot find", self.run_main(["kimchi_sim.py", "25", "2.5", "3"]))


if __name__ == "__main__":
    unittest.main(verbosity=2)
