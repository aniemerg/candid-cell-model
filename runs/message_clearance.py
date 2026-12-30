"""Finite DCP2 and XRN1 occupancy after one loss of translatable message.

Luo et al., Biochemistry (2020), PMC7641959 Table S2 motivate the
conditional association. The working hypothesis applies only after
message inactivation. Route shares and enzyme encounters are unmeasured.
The usual 0.5/T lumped exit is divided between cap-enzyme capture at
unit free DCP2 and an effective alternative fate. Each consumes the same
shortened message. Holding an enzyme temporarily removes it from all its
other clients. Enzyme synthesis and loss stay with l04_dcp2.

Human decapping (PMC139098) releases one methyl-GDP and a body accessible
to XRN1. Treat water as buffered and skip any residual tail or cofactor
delay. Use the existing illustrative DCP2 unit catalytic time and assume
unit encounter with XRN1. The 38 to 55 nt/s range comes from human reporter
fragment clearance (PMC6675935). Its use here, the midpoint and 600 s/T
are assumptions. Ignore pauses, ribosome protection and secondary structure.
One or two irreversible stages retain the same enzyme throughout. Only the
final stage returns it. Count digested bodies without claiming nucleotide
recovery. Alternative clearance exports both body and cap untracked.
"""

from cellmodel import (
    Component, Stock, T, U, cycle, external, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


def clearance(gene, key, active, shortened, loss, settings, start):
    from runs.clearance_inventory import cap, dcp2, xrn1

    reference, nt, fraction, speed, stages, row = settings
    rate = 600 * speed * stages / nt

    def new(suffix):
        amount = cell.stock(cytosol, key + suffix, U)
        start[amount] = 0 * U
        return amount

    class Clearance(Component):
        source = (
            f"{gene} {reference} ({nt} nt). Luo et al. Table S2 row {row}. "
            f"Assume fraction {fraction} at unit free DCP2 and {speed} nt/s. "
            "See runs.message_clearance for borrowing limits."
        )
        message: Stock = reads_amount(U)
        inactive: Stock = reads_amount(U)
        decapper: Stock = reads_amount(U)
        held: Stock = reads_amount(U)
        body: Stock = reads_amount(U)
        methyl_gdp: Stock = reads_amount(U)
        nuclease: Stock = reads_amount(U)
        if stages == 2:
            first: Stock = reads_amount(U)
        finishing: Stock = reads_amount(U)
        cleared: Stock = reads_amount(U)
        shortening = parameter(loss, nonnegative=True)
        encounter = parameter(0.5 * fraction / (U * T), nonnegative=True)
        alternative = parameter(0.5 * (1 - fraction) / T, nonnegative=True)
        turnover = parameter(1 / T, nonnegative=True)
        docking = parameter(1 / (U * T), nonnegative=True)
        digestion = parameter(rate / T, nonnegative=True)
        ceiling = parameter(2 / T, nonnegative=True)
        sharing = share(inactive, capacity=ceiling * inactive, grant=proportional)

        inactivate = flow(
            source=message, target=inactive, rate=shortening * message, publish_total=True,
        )
        clear = flow(
            source=inactive, target=external("rna_fragments"),
            rate=alternative * inactive, publish_total=True,
        )
        capture = cycle(
            rate=encounter * inactive * decapper,
            per_cycle=[spend(1, inactive), spend(1, decapper), form(1, held)],
        )
        decap = cycle(
            rate=turnover * held,
            per_cycle=[spend(1, held), form(1, decapper), form(1, methyl_gdp), form(1, body)],
            publish_extent=True,
        )
        engage = cycle(
            rate=docking * body * nuclease,
            per_cycle=[spend(1, body), spend(1, nuclease),
                       form(1, first if stages == 2 else finishing)],
        )
        if stages == 2:
            advance = flow(source=first, target=finishing, rate=digestion * first)
        complete = cycle(
            rate=digestion * finishing,
            per_cycle=[spend(1, finishing), form(1, cleared), form(1, nuclease)],
            publish_extent=True,
        )

    inputs = {"first": new("xrn1_early")} if stages == 2 else {}
    return Clearance(
        message=active, inactive=shortened, decapper=dcp2, held=new("dcp2_bound"),
        body=new("decapped_body"), methyl_gdp=cap, nuclease=xrn1,
        finishing=new("xrn1_late"), cleared=new("cleared_bodies"), **inputs,
    ).named(key + "decay")
