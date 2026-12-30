"""Short lysosomal pulse ending in GlcA2S-GlcNS without 6-O sulfate.

Q6UWY0 GO:0015024. PMC6031138, human ARSK assay on synthetic G2S0.
Extrapolate to this nonreducing motif on a longer chain. Compare the SGSH
uncapping extent at equal pulses with and without mature ARSK supply and
initial enzyme. Account for one released sulfate per ARSK event and one
free uronate per new SGSH substrate, with the chain retained throughout.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_sgsh import sulfate, sulfated
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucuronateTrimming(Component):
    source = (
        "Assume human GUSB (EC 3.2.1.31) requires prior 2-O desulfation "
        "to cleave terminal beta-glucuronate. Borrow SGSH low-load rate "
        "scale for each step. Assume permissive acidity and buffered water."
    )
    sulfatase: Stock = reads_amount(U)
    glycosidase: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    desulfation = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    uncap = cycle(
        rate=desulfation * sulfatase * capped,
        per_cycle=[move(1, capped, ready), form(1, sulfur)],
        publish_extent=True,
    )
    trim = cycle(
        rate=cleavage * glycosidase * ready,
        per_cycle=[move(1, ready, terminal), form(1, sugar)],
        publish_extent=True,
    )


arsk = cell.stock(lysosome, "active_arsk", U)
gusb = cell.stock(lysosome, "active_gusb", U)
capped = cell.stock(lysosome, "hs_terminal_glca2s_glcns", U)
ready = cell.stock(lysosome, "hs_terminal_glca_glcns", U)
sugar = cell.stock(lysosome, "free_glucuronate", U)
steps = GlucuronateTrimming(sulfatase=arsk, glycosidase=gusb, capped=capped,
                            ready=ready, terminal=sulfated, sulfur=sulfate, sugar=sugar)
parts: tuple[Component, ...] = (
    steps,
    *(synthesis(e, 0.1 * U / T, source="Assume steady mature delivery matching SGSH.")
      for e in (arsk, gusb)),
    *(degradation(e, 0.1 / T, source="Borrow SGSH 10 T lifetime.") for e in (arsk, gusb)),
)
# Add half the original SGSH cohort as a distinct capped pulse.
start: dict[Stock, Quantity] = {
    arsk: 1 * U, gusb: 1 * U, capped: 0.125 * U, ready: 0 * U, sugar: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_gusb = measured_lifetime("GUSB", gusb)
parts = life_gusb.renew(parts)
start.update(life_gusb.start)
