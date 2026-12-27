"""Combine explicitly. The order of two adjustments changes the result."""

from cellmodel import Quantity


def stimulate(rate: Quantity, by: int) -> Quantity:
    return rate * by


def limit(rate: Quantity, ceiling: Quantity) -> Quantity:
    return min(rate, ceiling)


def scale_then_limit(baseline: Quantity, by: int, ceiling: Quantity) -> Quantity:
    return limit(stimulate(baseline, by), ceiling)


def limit_then_scale(baseline: Quantity, by: int, ceiling: Quantity) -> Quantity:
    return stimulate(limit(baseline, ceiling), by)
