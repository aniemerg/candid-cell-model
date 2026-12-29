"""Retain UPF3B and its EJC through an alternative SMG1C encounter.

Reactome R-HSA-927889 (human, cytosol) and Kashima et al. 2006 support
junction-enhanced UPF1 phosphorylation. Existing UPF3B selection returns
both factors before SMG1C recruitment. Compete with that handoff for
the same selected RNA, retaining both through phosphorylation instead.
Assume UPF2 permissive. Use the same one-ATP licensing proxy as l04_smg1,
not a count of phosphosites. Return phosphorylated UPF1 on the original
RNA to both downstream SMG7 and background commitment routes.

Reuse the existing docking scale and assume a twofold enhancement of
phosphorylation while the EJC is present. The magnitude and simultaneous
release are hypothetical. Include docked in balances of SMG1C, UPF1,
UPF3B, EJC and message. No new substrate cohort or kinase supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_ejc as ejc, l04_smg1 as nmd, l10_exchange as energy, l10_upf3b as upf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionLicensing(Component):
    source = "R-HSA-927889. One UPF3B-loaded EJC per modeled qualifying RNA."
    selected: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(selected, capacity=ceiling * selected, grant=proportional)
    enhancement = parameter(2, nonnegative=True)
    recruit = cycle(
        rate=nmd.surveillance.association * selected * kinase * reader,
        per_cycle=[spend(1, selected), spend(1, kinase), spend(1, reader), form(1, complexed)],
    )
    license = cycle(
        rate=enhancement * nmd.surveillance.turnover * complexed * atp,
        per_cycle=[
            spend(1, complexed), spend(1, atp), form(1, adp), form(1, kinase),
            form(1, factor), form(1, junction), form(1, licensed),
        ],
        publish_extent=True,
    )


docked = cell.stock(cytosol, "ejc_upf3b_smg1c_upf1_rna", U)
licensing = JunctionLicensing(
    selected=upf.bound, kinase=nmd.active, reader=nmd.upf1, complexed=docked,
    factor=upf.upf3b, junction=ejc.free, licensed=nmd.marked, atp=energy.atp_c, adp=energy.adp_c,
)
parts: tuple[Component, ...] = (licensing,)
start: dict[Stock, Quantity] = {docked: 0 * U}
