"""Answers worked out on paper in chapter 1.

These are expectations for a future engine. Nothing in the package computed
them, and no function returns them as results.
"""

from cellmodel import Expectation, T, U

SOURCE = "Chapter 1, 'Change one starting fact'. Worked on paper."

CELL_1 = (
    Expectation("E.capped", False, SOURCE, at=1 * T),
    Expectation("exchange.add.total", 2 * U, SOURCE, at=1 * T),
    Expectation("exchange.remove.total", 1 * U, SOURCE, at=1 * T),
    Expectation("F.actin", 5 * U, SOURCE, at=1 * T),
    Expectation("L.actin", 3 * U, SOURCE, at=1 * T),
    Expectation("E.capped", True, SOURCE, at=3 * T),
    Expectation("exchange.add.total", 4 * U, SOURCE, at=3 * T),
    Expectation("exchange.remove.total", 2 * U, SOURCE, at=3 * T),
    Expectation("F.actin", 6 * U, SOURCE, at=3 * T),
    Expectation("L.actin", 2 * U, SOURCE, at=3 * T),
)

CELL_2 = (
    Expectation("E.capped", True, SOURCE, at=1 * T),
    Expectation("exchange.add.total", 2 * U, SOURCE, at=1 * T),
    Expectation("exchange.remove.total", 1 * U, SOURCE, at=1 * T),
    Expectation("F.actin", 5 * U, SOURCE, at=1 * T),
    Expectation("L.actin", 3 * U, SOURCE, at=1 * T),
    Expectation("E.capped", True, SOURCE, at=3 * T),
    Expectation("exchange.add.total", 2 * U, SOURCE, at=3 * T),
    Expectation("exchange.remove.total", 1 * U, SOURCE, at=3 * T),
    Expectation("F.actin", 5 * U, SOURCE, at=3 * T),
    Expectation("L.actin", 3 * U, SOURCE, at=3 * T),
)

# Both free-end rates set to 1 U/T in cell 1. The size stays at four while material turns over.
EQUAL_RATES = (
    Expectation("F.actin", 4 * U, SOURCE, at=1 * T),
    Expectation("exchange.add.total", 1 * U, SOURCE, at=1 * T),
    Expectation("exchange.remove.total", 1 * U, SOURCE, at=1 * T),
)
