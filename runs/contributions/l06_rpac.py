"""CPX-2386, PMID 34887565 and UniProt O15160 human polymerase cores.

One RPAC1 and one RPAC2 per Pol I or Pol III. Resolve competition
for a shared subassembly. Model pairing before commitment, without
requiring an obligate free intermediate. Pool any metal loading with
assembly. Do not assign a count from the unresolved complex entry.

Move a fraction of l05_polr1e.incomplete and l07_pol3.pol3g to their
respective deficient sets. The Pol I product still needs RPA49/RPA34
and RPA2 before SL1 can recruit it to make 47S. Pol III-G receives a
complete enzyme that can supply pre-tRNA to RNase P. Count one of each
chain across pair, committed sets and assembled enzymes through their
existing retirement. No second transcription or holoenzyme supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l05_polr1e as assembly, l07_pol3 as third
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class CorePair(assembly.RpaPair):
    source = (
        "Use reversible 1:1 pairing as for RPA49/RPA34, with RPAC1 "
        "and RPAC2 respectively in those ports. Assume 2/(U T) "
        "association and 0.5/T dissociation."
    )


class CoreEntry(assembly.pol.PolICompletion):
    source = "Borrow RPA2 capture at 2/(U T) for each core. No preferential partition assumed."


rpac1, rpac2, pair, first_missing, third_missing = (
    cell.stock(nucleus, name, U) for name in (
        "unassembled_polr1c", "unassembled_polr1d", "rpac1_rpac2",
        "pol_i_without_rpac_rpa49_rpa34_rpa2", "pol_iii_g_without_rpac",
    )
)
parts: tuple[Component, ...] = (
    CorePair(rpa49=rpac1, rpa34=rpac2, dimer=pair),
    Access(pool=pair).named("rpac_pair_access"),
    CoreEntry(subunit=pair, partial=first_missing, complete=assembly.incomplete).named("pol_i_rpac"),
    CoreEntry(subunit=pair, partial=third_missing, complete=third.pol3g).named("pol_iii_g_rpac"),
    *(part for subunit, name in ((rpac1, "rpac1"), (rpac2, "rpac2")) for part in (
        Access(pool=subunit).named(name + "_access"),
        synthesis(subunit, 0 * U / T, source="Optional free nuclear delivery. No free fraction from hepatocyte totals."),
        degradation(subunit, 0.1 / T, source="Borrow free RPA2 loss without mapping hepatocyte hours."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rpac1, rpac2, pair, first_missing, third_missing)}


# POLR1C (UniProt O15160, GO:0003899) supplies the nucleus pool read by CorePair.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "POLR1C", rpac1, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
