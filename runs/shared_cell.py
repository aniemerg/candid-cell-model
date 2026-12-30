"""One illustrative nuclear inventory from PRC2 assembly to Pol II recycling.

Run with python -m runs.shared_cell. U and T are arbitrary units.
Use --sc01 for the original example, --short for the entire installed inventory
or --kdm6a for a protein turnover comparison. Sources are given with each component.
Coexistence, shared material, stoichiometry, allocation and rates are assumptions.
No measurements, cell type, genomic locations or expression outcomes are implied.
"""

from argparse import ArgumentParser
from functools import cache

from cellmodel import (
    Approximate, Component, Known, Quantity, Result, Run, Stock, T, U, compose,
    left_edge, parameter, proportional, reads_amount, run, share,
)
from runs import accessibility, acetylation, contributions, expression_inventory, methylation
from runs.nuclear_inventory import (
    acetylated as acetylated, bound1 as bound1, bound2 as bound2, brd4_bound as brd4_bound,
    cell as cell, free1 as free1, free2 as free2, h2a as h2a, h2aub as h2aub, marked as marked,
    nucleus as nucleus, nurd as nurd, sc01_inventory, shared as shared,
    specific1 as specific1, specific2 as specific2, unmarked as unmarked,
)
from runs.protein_turnover import check_owners
from runs.prc2_assembly import VariantAssembly
from runs.prc2_sites import SiteAccess, VariantMarking


class PartnerAccess(Component):
    """An illustrative ceiling on combined use of the free common sets."""

    source = "Scale simultaneous requests in proportion to demand if the budget binds."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(available, capacity=ceiling * available, grant=proportional)


assembly1 = VariantAssembly(
    free=free1, shared=shared, specific=specific1, assembled=bound1,
).named("assemble_2320")
assembly2 = VariantAssembly(
    free=free2, shared=shared, specific=specific2, assembled=bound2,
).named("assemble_2329")
mark1 = VariantMarking(catalyst=bound1, unmarked=unmarked, marked=marked).named("mark_2320")
mark2 = VariantMarking(catalyst=bound2, unmarked=unmarked, marked=marked).named("mark_2329")
partners = PartnerAccess(available=shared)
sites = SiteAccess(unmarked=unmarked)
core = (assembly1, assembly2, mark1, mark2, partners, sites)
model = compose(sc01_inventory, *core)

# Each comparison below changes one input and keeps both writers in the model.
both = run(
    model, label="Both",
    start={
        free1: 1 * U, free2: 1 * U, shared: 1 * U,
        specific1: 1 * U, specific2: 1 * U,
        bound1: 0 * U, bound2: 0 * U,
        unmarked: 4 * U, marked: 0 * U,
    },
    until=4 * T,
)
first_only = both.changing({free2: 0 * U}, label="EZH1 only")
second_only = both.changing({free1: 0 * U}, label="EZH2 only")
second_inactive = both.with_parameters(
    {mark2.activity: 0 / (U * T)}, label="Both, writer 2 off",
)


def exchanging_partners() -> Run:
    """Let free SUZ12, RBBP7, EPOP and EED re-enter the shared PRC2 sets."""
    from runs.contributions.bl_prc2_partners import mixing
    return donor_limited().with_parameters(
        {mixing.speed: 1 / T}, label="PRC2 with reversible partner sets",
    )


def donor_limited() -> Run:
    """Use separate SAM-dependent mono-, di- and trimethyl transfers for both PRC2 variants.

    Use mark_2320.third.extent and mark_2329.third.extent for terminal
    writes in this case. Free KDM6A uses separate oxidative steps.
    """
    return _combined(resolve_prc2=True).solved_by(left_edge(0.01 * T))


def _combined(*, resolve_prc2: bool = False) -> Run:
    """Wire every active component to one cell. A missing initial value is an error."""
    modules = (methylation, acetylation, accessibility, *contributions.installed())
    parts = [part for module in modules for part in module.parts]
    check_owners(parts)
    active_core = core
    if resolve_prc2:
        from runs.prc2_transfers import writers
        from runs.kdm6a_oxidation import oxidation
        parts = [oxidation if part is methylation.eraser else part for part in parts]
        from runs.contributions import bl_h2a_write_7544 as ligase
        parts = [p for p in parts if p is not methylation.prc1 and p is not ligase.buffered]
        parts.append(ligase.explicit)
        from runs.contributions import bl_h2a_erase_414 as hydrolase
        parts = [p for p in parts if p is not methylation.prdub and p is not hydrolase.access]
        parts.append(hydrolase.explicit)
        active_core = (assembly1, assembly2, *writers(), partners, sites)
    combined = compose(cell, *active_core, *parts)
    keys = [f.key for part in combined.contributions for f in part.facts]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate stock declaration")
    initial = dict(both.start)
    extra = {acetylated: 0 * U, brd4_bound: 0 * U, h2a: 4 * U, h2aub: 0 * U, nurd: 1 * U}
    for values in (extra, expression_inventory.start, *(module.start for module in modules)):
        for stock, amount in values.items():
            if stock.key in initial:
                raise ValueError(f"Two initial values for {stock.key}")
            initial[stock.key] = amount
    if set(keys) != initial.keys():
        raise ValueError(f"Inventory and starting amounts differ: {set(keys) ^ initial.keys()}")
    # The inventory has competing cycles requiring several scarce substrates,
    # e.g. the PRPS1 kinase requests both ATP and an unmodified chain. Assume
    # concurrent reservations with no redistribution. Each cycle runs at its
    # smallest award and spends all substrates in that common stoichiometry.
    return run(combined, label="Shared nucleus", start=initial, until=4 * T).with_independent_grants()


# The adaptive probe can report spurious overdrafts at time zero when
# successive empty RNA and protein pools begin to fill. Approximate only
# this expanded scenario with rates held at each 0.01 T step's left edge.
# Values depend on step size. This is a numerical choice, not a cell delay.
# Build on first use so the small examples can still run independently.
@cache
def _expanded() -> Run:
    return _combined().solved_by(left_edge(0.01 * T))


def __getattr__(name: str) -> Run:
    """Let other modules read `shared_cell.expanded` as if it were built here."""
    if name == "expanded":
        return _expanded()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def stop_writing(at: Quantity = 4 * T) -> Run:
    """Start a fresh interval from computed stocks, with only PRC2 writing disabled.

    Only continuous stocks carry state here. Elapsed time and cumulative totals
    restart at zero. An unresolved state cannot seed a restart.
    """
    return _stop_after(_expanded().execute(until=at))


def _stop_after(previous: Result) -> Run:
    if previous.run.model is not _expanded().model:
        raise ValueError("Expected the expanded cell")
    if previous.status != "settled":
        raise ValueError(f"Cannot restart from {previous.status} state")
    amounts: dict[str, Quantity] = {}
    for key in _expanded().start:
        answer = previous.value(key)
        if not isinstance(answer, (Known, Approximate)) or not isinstance(answer.value, Quantity):
            raise ValueError(f"Cannot carry {key} forward: {answer}")
        amounts[key] = answer.value
    return previous.run.changing(amounts, label="End of writing").with_parameters(
        {mark1.activity: 0 / (U * T), mark2.activity: 0 / (U * T)},
        label="PRC2 writing stopped",
    )


def sc01() -> None:
    print("Illustrative stocks and cumulative marks (U), time (T)")
    print(f"{'Scenario':<19} {'T':>2}  {'Free sets':>10} {'CPX-2320':>10} {'CPX-2329':>10}"
          f" {'By 2320':>10} {'By 2329':>10} {'Marked':>10}")
    columns = (shared, bound1, bound2, mark1.methylate.total, mark2.methylate.total, marked)
    for plan in (first_only, second_only, both, second_inactive):
        result = plan.execute()
        if result.status != "settled":
            raise RuntimeError(f"{plan.label} ended with status {result.status}")
        for t in (0, 1, 2, 4):
            row = []
            for key in columns:
                answer = result.value(key, at=t * T)
                if not isinstance(answer, (Known, Approximate)) or not isinstance(answer.value, Quantity):
                    raise ValueError(f"{key} at {t} T gave {answer}")
                row.append(f"{float(answer.value.value):10.4f}")
            print(f"{plan.label:<19} {t:2}  " + " ".join(row))


def persistence() -> tuple[Result, Result, Result]:
    """Start both comparison intervals from the very same computed inventory."""
    writing = _expanded().execute()
    stopped = _stop_after(writing)
    retained = stopped.with_parameters(
        {methylation.eraser.activity: 0 / T}, label="PRC2 and erasure stopped"
    )
    return writing, stopped.execute(), retained.execute()


def kdm6a_comparison() -> tuple[Result, Result, Result]:
    """Pause writing once, then separate loss of catalysis from loss of supply."""
    control = stop_writing()
    inactive = control.with_parameters(
        {methylation.eraser.activity: 0 / T}, label="KDM6A catalysis off",
    )
    depleting = control.with_parameters(
        {methylation.kdm6a_supply.rate: 0 * U / T}, label="KDM6A synthesis off",
    )
    return control.execute(), inactive.execute(), depleting.execute()


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    view = parser.add_mutually_exclusive_group()
    view.add_argument("--sc01", action="store_true", help="print the original two-writer comparison")
    view.add_argument("--kdm6a", action="store_true", help="compare loss of synthesis and catalysis")
    view.add_argument("--short", action="store_true", help="evolve all installed donors in illustrative U and T")
    parser.add_argument("--steps", type=int, default=5, help="number of 0.01 T intervals with --short")
    parser.add_argument("--resolve-prc2", action="store_true", help="open the optional PRC2 reactions with --short")
    parser.add_argument("--inventory", help="optional destination for --short inventory tables")
    args = parser.parse_args()
    if args.short:
        if args.steps <= 0:
            parser.error("--steps must be positive")
        from runs.inventory_run import exercise
        exercise(_combined, args.steps, args.resolve_prc2, args.inventory)
        return
    if args.inventory or args.resolve_prc2 or args.steps != 5:
        parser.error("--inventory, --resolve-prc2 and --steps require --short")
    if args.sc01:
        sc01()
        return
    columns = {
        "H3K27me": marked, "H3K27ac": acetylated, "CDYL2": methylation.cdyl2_bound,
        "H2Aub": h2aub, "BRD4": brd4_bound, "Open": accessibility.opened,
        "Paused": accessibility.paused, "Productive": accessibility.productive,
    }
    print("Illustrative amounts (U) and time (T). CDYL2 and BRD4 show recruited amounts.")
    print("Approximate expanded run with a fixed left-edge step of 0.01 T.")
    if args.kdm6a:
        print("All three runs start when both PRC2 writers stop. Only the indicated KDM6A process changes.")
        columns = {"KDM6A": methylation.kdm6a, "H3K27me": marked, "H3K27ac": acetylated,
                   "CDYL2": methylation.cdyl2_bound, "Open": accessibility.opened}
        results = kdm6a_comparison()
    else:
        print("Both stop scenarios start from the end of writing. Their clocks restart at zero.")
        results = persistence()
    print(f"{'Phase':<26} {'T':>2} " + " ".join(f"{label:>10}" for label in columns))
    for result in results:
        if result.status != "settled":
            raise RuntimeError(f"{result.run.label} ended with status {result.status}")
        for t in (0, 1, 2, 4):
            row = []
            for stock in columns.values():
                answer = result.value(stock, at=t * T)
                if not isinstance(answer, (Known, Approximate)) or not isinstance(answer.value, Quantity):
                    raise ValueError(f"{stock.key} at {t} T gave {answer}")
                row.append(f"{float(answer.value.value):10.4f}")
            print(f"{result.run.label:<26} {t:2} " + " ".join(row))


if __name__ == "__main__":
    main()
