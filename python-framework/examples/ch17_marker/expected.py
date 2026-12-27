"""Answers worked out on paper in chapter 17. Expectations for a future engine."""

from fractions import Fraction

from cellmodel import Expectation, T, U

JOIN = "Chapter 17, 'Work through the join'. Worked on paper."
TIE = "Chapter 17, 'Make the authors disagree on purpose'. Worked on paper."
LAW = "Chapter 17, 'Replace one law'. Worked on paper."

FIRST_START = (
    Expectation("F.actin", 5 * U, JOIN, at=1 * T),
    Expectation("E.capped", False, JOIN, at=1 * T),
    Expectation("marker.attach.history", (Fraction(3, 2) * T,), JOIN),
    Expectation("F.actin", 6 * U, JOIN, at=3 * T),
    Expectation("E.capped", True, JOIN, at=3 * T),
)

EDITED_START = (
    Expectation("F.actin", 5 * U, JOIN, at=1 * T),
    Expectation("E.capped", True, JOIN, at=1 * T),
    Expectation("marker.attach.history", (), JOIN),
    Expectation("F.actin", 5 * U, JOIN, at=3 * T),
)

# Threshold 6 U in the first start. The cap and the marker come due together at 2 T.
CAP_FIRST = (
    Expectation("marker.attach.history", (), TIE),
    Expectation("F.actin", 6 * U, TIE, at=3 * T),
    Expectation("E.capped", True, TIE, at=3 * T),
)
MARKER_FIRST = (
    Expectation("marker.attach.history", (2 * T,), TIE),
    Expectation("F.actin", 6 * U, TIE, at=3 * T),
    Expectation("E.capped", True, TIE, at=3 * T),
)

# Both rates 1 U/T. The amount stays at four. Turnover still happens until the cap.
EQUAL_RATES = (
    Expectation("F.actin", 4 * U, LAW, at=3 * T),
    Expectation("marker.attach.history", (), LAW),
    Expectation("exchange.add.total", 2 * U, LAW, at=3 * T),
    Expectation("exchange.remove.total", 2 * U, LAW, at=3 * T),
)
