"""A small, uncalibrated EZH1–PRC2 example. Run with python -m runs.ezh1.

The qualitative connection is from UniProt Q92800 and Complex Portal CPX-2320.
The stocks, lumping, rate laws and all numbers are teaching assumptions.
U and T are abstract amounts and times. Nothing is executed on import.
"""

from cellmodel import (
    Approximate,
    Cell,
    Component,
    Known,
    Quantity,
    Stock,
    T,
    U,
    compose,
    cycle,
    form,
    parameter,
    reads_amount,
    run,
    spend,
)
from runs.h3k27 import H3K27Marking as H3K27Marking


class PRC2Assembly(Component):
    """One partner unit stands for all the other material needed for one complex."""

    source = "EZH1-containing PRC2. The effective 1:1 assembly and release are hypothetical."
    free_ezh1: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)

    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)

    assemble = cycle(
        rate=association * free_ezh1 * partners,
        per_cycle=[spend(1, free_ezh1), spend(1, partners), form(1, assembled)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * assembled,
        per_cycle=[spend(1, assembled), form(1, free_ezh1), form(1, partners)],
        publish_extent=True,
    )


cell = Cell("cell", source="One illustrative nuclear inventory. No measured quantities.")
nucleus = cell.subject("nucleus", "compartment")
free_ezh1 = cell.stock(nucleus, "free_ezh1", U)
partners = cell.stock(nucleus, "free_partner_sets", U)
ezh1_prc2 = cell.stock(nucleus, "ezh1_prc2", U)
unmarked = cell.stock(nucleus, "h3k27_unmarked", U)
marked = cell.stock(nucleus, "h3k27_methylated", U)

assembly = PRC2Assembly(free_ezh1=free_ezh1, partners=partners, assembled=ezh1_prc2)
chromatin = H3K27Marking(catalyst=ezh1_prc2, unmarked=unmarked, marked=marked)
model = compose(cell, assembly, chromatin)

example = run(
    model,
    label="EZH1 starts free",
    start={free_ezh1: 1 * U, partners: 1 * U, ezh1_prc2: 0 * U, unmarked: 4 * U, marked: 0 * U},
    until=4 * T,
)
no_ezh1 = example.changing({free_ezh1: 0 * U}, label="No EZH1")
no_partners = example.changing({partners: 0 * U}, label="No partner sets")
inactive = example.with_parameters({chromatin.activity: 0 / (U * T)}, label="No marking activity")


def main() -> None:
    columns = (free_ezh1, partners, ezh1_prc2, unmarked, marked)
    print("Illustrative amounts (U) and time (T)")
    print(f"{'Run':22} {'T':>3} {'Free EZH1':>10} {'Partners':>10} {'PRC2':>10} "
          f"{'Unmarked':>10} {'Marked':>10}")
    for plan in (example, no_ezh1, no_partners, inactive):
        result = plan.execute()
        if result.status != "settled":
            raise RuntimeError(f"{plan.label} ended with status {result.status}")
        for time in ((0, 1, 2, 4) if plan is example else (4,)):
            amounts = []
            for stock in columns:
                answer = result.value(stock, at=time * T)
                if not isinstance(answer, (Known, Approximate)) or not isinstance(answer.value, Quantity):
                    raise ValueError(f"{stock.key} at {time} T gave {answer}")
                amounts.append(f"{float(answer.value.value):10.4f}")
            print(f"{plan.label:22} {time:3} " + " ".join(amounts))


if __name__ == "__main__":
    main()
