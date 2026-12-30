"""A Golgi PAPS pulse shared by a lipid and a secretory protein.

R03 Q99999 row 645178 (RHEA:20613, 41744, 43304). UniProt Q99999
and PMID 8830034 support sulfation of galactosylceramide. PMID 20462768,
human TPST2 peptide assays, supports PAPS to PAP turnover per modified
tyrosine. Assume both see a common luminal donor pool and a single
accessible site per protein. Use COPII stage addresses in cytosol.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sulfation(Component):
    source = (
        "PMIDs 8830034 and 20462768. Approximate low-load forward transfer, "
        "pooling binding steps and ignoring PAP inhibition. Choose equal "
        "1/T hazards at unit donor and enzyme to isolate availability. "
        "Hold products in Golgi over the short pulse."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, spent), form(1, product)],
        publish_extent=True,
    )


class SulfateAccess(Component):
    source = "Allow both reference transfer rates at unit input and share proportionally beyond."
    donor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)


paps = cell.stock(cytosol, "golgi_paps", U)
pap = cell.stock(cytosol, "golgi_pap", U)
gal3st1 = cell.stock(cytosol, "golgi_gal3st1", U)
tpst2 = cell.stock(cytosol, "golgi_tpst2", U)
galcer = cell.stock(cytosol, "golgi_galactosylceramide", U)
sulfatide = cell.stock(cytosol, "golgi_sulfatide", U)
er = cell.stock(cytosol, "er_tpst_client", U)
loaded = cell.stock(cytosol, "copii_tpst_client", U)
outbound = cell.stock(cytosol, "outbound_tpst_client", U)
cargo = cell.stock(cytosol, "golgi_tpst_client", U)
modified = cell.stock(cytosol, "golgi_sulfated_client", U)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=cargo).named("tpst_cargo_export")
lipid = Sulfation(active=gal3st1, donor=paps, spent=pap, acceptor=galcer, product=sulfatide).named("gal3st1")
protein = Sulfation(active=tpst2, donor=paps, spent=pap, acceptor=cargo, product=modified).named("tpst2")
parts: tuple[Component, ...] = (
    export, lipid, protein, SulfateAccess(donor=paps),
    # One policy for Golgi PAP, now carried out by the SLC35B3 antiport
    # (l11_slc35b3) and hydrolysed in the lumen by IMPAD1 (l06_impad1).
    SulfateAccess(donor=pap).named("golgi_pap_access"),
    *(synthesis(s, 0.02 * U / T, source="Assume balanced Golgi delivery at unit abundance.")
      for s in (gal3st1, tpst2)),
    *(degradation(s, 0.02 / T, source="Borrow l12_osbp SGMS1 lifetime of 50 T.")
      for s in (gal3st1, tpst2)),
)
# Pulse ER client and vary GalCer. Include GAL3ST4 and other transfers in PAP yield.
# No added cargo by default. Donor and enzyme amounts are illustrative.
start: dict[Stock, Quantity] = {
    paps: 1 * U, pap: 0 * U, gal3st1: 1 * U, tpst2: 1 * U, galcer: 0 * U, sulfatide: 0 * U,
    er: 0 * U, loaded: 0 * U, outbound: 0 * U, cargo: 0 * U, modified: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_tpst2 = measured_lifetime("TPST2", tpst2)
parts = life_tpst2.renew(parts)
start.update(life_tpst2.start)
