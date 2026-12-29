"""Wall-associated CEP44 decides how much rootletin reaches the proximal end.

UPB-Q5TZA2-Q9C0F1 (UniProtKB 2026_04, Q9C0F1 FUNCTION and SUBUNIT,
citing PMID 31974111, Hossain 2020, J Cell Sci). CEP44 sits at the
proximal end of mother and daughter centrioles, interacts with CROCC,
regulates rootletin stability and its localization to the centrosome
and acts in centrosome cohesion. PMID 32060285 is the centriole wall
and POC1B role already in l12_cep44. The abstract of PMID 31974111
could not be retrieved in this pass. The curated UniProt statements
are the source used.

l12_crocc starts with rootletin already at the proximal end. Add the
step before it. Unlocalized rootletin either arrives at the proximal
pool, at a rate set by CEP44 on the wall, or is retired. More CEP44
therefore leaves more rootletin for the CEP250 contact, for NEK2
release at mitotic entry and for whatever else draws on that pool.

The interaction is represented as CEP44-dependent arrival. CEP44 is
a retained cue and no CEP44:CROCC complex stock is made, because no
stoichiometry is reported and the proximal rootletin of l12_crocc
has to stay one pool. Both locations are centrosomal, so there is no
compartment to reconcile, only soluble against proximal rootletin.

Not modeled: loss of rootletin that is already localized when CEP44
is removed. Rootletin supplied directly to l12_crocc stays put, as
before. Hepatocyte CROCC copies (2.89e4 per cell, PMID 35579278 EV2
Table 3 row 6291) are whole-cell and set no U here.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep44 import occupied, resident
from runs.contributions.l12_crocc import free as proximal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProximalArrival(Component):
    source = (
        "Direction from PMID 31974111 through UniProt Q9C0F1. No rate "
        "is reported. Borrow the l01_ccdc68 form: limiting arrival at "
        "1/T with a 1 U half-response to the cue. The cue is CEP44 "
        "docked at or incorporated into the wall in l12_cep44. Soluble "
        "CEP44 does not count. No arrival without wall CEP44 is an "
        "assumption that makes CEP44 required, not a measured zero."
    )
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    built: Stock = reads_amount(U)
    on = parameter(1 / T, nonnegative=True)
    _cue = docked + built
    arrive = flow(source=mobile, target=local, rate=on * mobile * _cue / (1 * U + _cue),
                  publish_total=True)


mobile = cell.stock(cytosol, "mobile_crocc", U)
parts: tuple[Component, ...] = (
    ProximalArrival(mobile=mobile, local=proximal, docked=occupied,
                    built=resident).named("l12b_cep44_crocc_arrival"),
    # Arrival and retirement both draw on unlocalized rootletin.
    Access(pool=mobile).named("l12b_mobile_crocc_access"),
    synthesis(mobile, 0 * U / T, source="Optional supply of unlocalized rootletin."),
    degradation(mobile, 0.1 / T, source="Assume a 10 T lifetime for rootletin that has not "
                "reached the proximal end. Stability is CEP44-dependent in PMID 31974111. "
                "The lifetime itself is not measured."),
)
# Compare proximal rootletin, CEP250 contacts and NEK2 release after equal
# pulses of unlocalized rootletin as wall CEP44 varies. Add mobile to the
# CROCC balance of l12_crocc. CEP44 totals are unchanged. No unlocalized
# rootletin by default.
start: dict[Stock, Quantity] = {mobile: 0 * U}
