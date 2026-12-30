"""Stress the v8 archived report comparator without rerunning the experiment."""

from decimal import Decimal
import unittest

if __package__:
    from . import test_v8_reproduction as reproduction
else:
    import test_v8_reproduction as reproduction


# One-based report line and the number of measured fields at its right edge.
# The published layout is specified independently of the comparator's parser.
FIELDS = {**dict.fromkeys(range(3, 7), 2), **dict.fromkeys(range(10, 13), 4),
          **dict.fromkeys(range(15, 24), 2)}


class ArchivedReportTests(unittest.TestCase):
    def setUp(self):
        self.report = (reproduction.EDITION / "checks.txt").read_text(encoding="utf-8")
        self.lines = self.report.splitlines()
        # A separate, unstarted case lets a failing subtest raise AssertionError.
        self.compare = reproduction.ObservationalIdentityVIII().compare_report

    def test_exact_and_crlf_reports(self):
        self.compare(self.report, self.report)
        self.compare(self.report, "\r\n".join(self.lines) + "\r\n")

    def test_each_row_is_required_in_order_with_its_original_label(self):
        for i, text in enumerate(self.lines):
            before, after = self.lines[:i], self.lines[i + 1:]
            for change, middle in (("missing", []), ("repeated", [text, text]),
                                   ("renamed", ["changed " + text])):
                with self.subTest(line=i + 1, change=change), self.assertRaises(AssertionError):
                    self.compare(self.report, "\n".join(before + middle + after))
        for i in range(len(self.lines) - 1):
            swapped = self.lines.copy()
            swapped[i], swapped[i + 1] = swapped[i + 1], swapped[i]
            with self.subTest(swapped=i + 1), self.assertRaises(AssertionError):
                self.compare(self.report, "\n".join(swapped))

    def test_each_measurement_accepts_rounding_and_rejects_drift_or_nonfinite_values(self):
        checked = 0
        for line, count in FIELDS.items():
            values = self.lines[line - 1].rsplit(" ", count)
            for column in range(1, count + 1):
                checked += 1
                value = Decimal(values[column])
                unit = Decimal(1).scaleb(value.as_tuple().exponent)

                def changed(replacement):
                    cells, rows = values.copy(), self.lines.copy()
                    cells[column] = str(replacement)
                    rows[line - 1] = " ".join(cells)
                    return "\n".join(rows)

                for direction in (-1, 1):
                    with self.subTest(line=line, column=column, direction=direction):
                        self.compare(self.report, changed(value + direction * unit))
                        with self.assertRaises(AssertionError):
                            self.compare(self.report, changed(value + 3 * direction * unit))
                for invalid in ("nan", "inf", "-inf"):
                    with self.subTest(line=line, column=column, invalid=invalid), self.assertRaises(AssertionError):
                        self.compare(self.report, changed(invalid))
        self.assertEqual(checked, 38)


if __name__ == "__main__":
    unittest.main()
