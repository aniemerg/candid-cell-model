"""Resolve the MRG15-dependent H3K36me2 contribution of human ASH1L.

Q9NR48 lists net trimethylation (RHEA:60324). For this particular
complex use the experimentally supported dimethyl endpoint in
Structure 2019 S0969212619300164. Structure 2023 S0969212623002447
supports MRG15-dependent nucleosome engagement. Track a minimal
1:1 complex without specifying an allosteric mechanism. Omit the
weak background activity of isolated ASH1L.

Compare equal K36me0 and ASH1L inputs with variable free MRG15.
Each assembled complex removes one of each free partner. Separate
SAM transfers can restore me2 after KDM2A removal and supply the
DNMT3A signal. Preserve all four K36 forms and charge one SAH per
step. Supply no new histones or independent methyl donor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l07_ehmt1 import HeterodimerWriting
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_k36_cycle import me0
from runs.contributions.l07_kdm4a import me1, me2
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class AMCAssembly(BAF45Binding):
    source = "S0969212623002447. Assume 1/(U T) encounter and 2 T residence as for GLP/G9a."


class AMCWriting(HeterodimerWriting):
    source = "Match NSD1 1 U site and donor half responses and 0.5/T turnover to isolate assembly."


ash = cell.stock(nucleus, "free_ash1l", U)
mrg = cell.stock(nucleus, "free_morf4l1", U)
active = cell.stock(nucleus, "ash1l_mrg15", U)
parts: tuple[Component, ...] = (
    AMCAssembly(scaffold=ash, partner=mrg, assembled=active),
    AMCWriting(active=active, zero=me0, mono=me1, di=me2, donor=sam, spent=sah),
)
for partner in (ash, mrg):
    parts += (
        RemodelerAccess(pool=partner).named("access_" + partner.key.replace(".", "_")),
        synthesis(partner, 0.05 * U / T, source="Assume effective replacement at 0.5 U free."),
        degradation(partner, 0.1 / T, source="Assume 10 T lifetime while free."),
    )
start: dict[Stock, Quantity] = {ash: 0.5 * U, mrg: 0.5 * U, active: 0 * U}


# ASH1L (UniProt Q9NR48, RHEA:60324) supplies the nucleus pool read by AMCAssembly.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ASH1L", ash, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
