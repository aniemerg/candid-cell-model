"""R-HSA-8952726. SLC38A9 carries lysosomal arginine out on the Rag machine.

The Reactome reaction moves L-arginine from the lysosomal lumen to the
cytosol with Ragulator and the Rag GTPases as the catalyst group.
PMID 25561175 (Rebsamen et al. 2015, abstract read, purified human
SLC38A9 in liposomes with the lysosomal orientation) shows transport of
arginine, glutamine and asparagine at acid pH with luminal sodium, and
that losing SLC38A9 blocks amino-acid-induced mTORC1 activation.
PMID 25963655 and PMID 25567906 are the companion 2015 studies; their
abstracts were not read here, so nothing is taken from them.

The cell had three uses of this carrier and not this one. l09_ppt1 exports
leucine from digested cargo, l09_slc38a9_gln exports glutamine, and
l09_tm4sf5 moves lumenal arginine out, but only through a TM4SF5 and
mTORC1 complex, the hepatic route of PMID 30956113. The plain
Ragulator-dependent arginine efflux, which is what the Rag machine in the
event stands for, was missing, so arginine could leave only where TM4SF5
was supplied.

Source and destination. Lumenal arginine, which digestion of autophagic
cargo now supplies in l09_ppt1, falls, and the cytosolic arginine of
l06_arg1 rises. What uses the delivered cargo: arginase, the TM4SF5 sensor
itself, and every other cytosolic arginine consumer; the carrier is kept
and reused each cycle, and the Ragulator and Rag dimer are read, not
consumed.

What competes. One carrier pool, one site: arginine, leucine and glutamine
now all appear in each other's denominators, so digestion-derived leucine
slows arginine efflux and the reverse, and carrier held on TM4SF5 or on a
Rag dimer in l10_slc38a9_raga is unavailable to all three. The rival ports
for arginine were added to the leucine and glutamine owners for this.

Lumenal arginine starts at zero, as do Ragulator and the Rag dimers, so the
default cell is unchanged. Supply arginine with a digestion pulse and
compare cytosolic arginine, leucine release and surface mTORC1 as Ragulator
varies. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_snat7 import lumen as glutamine, sodium
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l06_gator import gtp as rag
from runs.contributions.l08_zinc import acid
from runs.contributions.l09_ppt1 import carrier, lumen as leucine, lysosomal_arginine
from runs.contributions.l11_arl5b import gef as ragulator


class ArginineExport(Component):
    source = (
        "R-HSA-8952726 and PMID 25561175, which give the substrate, the acid "
        "and sodium requirements and the direction but no rate for arginine. "
        "Assume the 1/T per-carrier turnover of the leucine route in l09_ppt1 "
        "with the same 1 U half response and one shared site, and the same "
        "0.25 U sodium and 1 U acid half responses as the glutamine route. "
        "Net sodium movement was not resolved, so none is charged. The "
        "Ragulator and Rag dependence is a requirement with a 0.5 U half "
        "response on each, which is an assumption: the event lists them as "
        "the catalyst group, and whether they gate transport or only share "
        "the complex is unresolved. Outward direction only. The 39 mM "
        "arginine figure of l09_ppt1 concerns transport, not activation, and "
        "is still not converted to U."
    )
    carrier: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    rival: Stock = reads_amount(U)
    second_rival: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ragulator: Stock = reads_amount(U)
    rag: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    sodium_half = parameter(0.25 * U, within=(0.001, 1000))
    acid_half = parameter(1 * U, within=(0.001, 1000))
    machine_half = parameter(0.5 * U, within=(0.001, 1000))
    export = flow(source=stored, target=cytosolic, rate=(
        turnover * carrier * stored / (half + stored + rival + second_rival)
        * sodium / (sodium_half + sodium) * acid / (acid_half + acid)
        * ragulator / (machine_half + ragulator) * rag / (machine_half + rag)
    ), publish_total=True)


parts: tuple[Component, ...] = (
    ArginineExport(carrier=carrier, stored=lysosomal_arginine, rival=leucine,
                   second_rival=glutamine, sodium=sodium, acid=acid, ragulator=ragulator,
                   rag=rag, cytosolic=arginine).named("l09_slc38a9_arginine_export"),
)
start: dict[Stock, Quantity] = {}
