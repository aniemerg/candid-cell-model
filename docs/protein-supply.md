# Following a protein through the shared cell

In [the shared cell](../runs/shared_cell.py), the amount a reaction reads as its enzyme can depend on ribosomes, assembly partners, cofactors and protein loss. These examples follow the same inventory across files. They describe the equations as written. No trajectory or fit to a whole cell has been established.

## GMPS connects expression to the purine pools

Start in [l10_gmps.py](../runs/contributions/l10_gmps.py). The `expression_birth` object delivers **unassembled GMPS chains**. A completed chain frees a ribosome. It cannot aminate XMP yet.

1. [Expression](../runs/expression_sources.py) selects exactly one source for the chain. GMPS uses the detailed route by default.
2. [Assembly](../runs/oligomerization.py) consumes two free chains. For GMPS the active amount counts chains in dimers, so one dimer adds two active equivalents. Dissociation returns both. Free-chain loss competes with pairing.
3. `XmpAmination` reads the resulting `active` pool. Its glutamine route spends XMP, glutamine and ATP, forming GMP, glutamate, AMP and pyrophosphate. The alternative ammonia route uses the same limited enzyme capacity. Both leave the catalyst available.

The original mature supply at time zero is still present. Reducing transcript production can first affect new chains while already assembled enzyme continues to act.

## Three different constraints on activity

| Constraint | Where to look | What changes downstream |
| --- | --- | --- |
| A cofactor can limit activation | [PKLR](../runs/contributions/l10_pyruvate.py) and [magnesium loading](../runs/contributions/bl_cof_pklr.py) | Incoming protein is unloaded. Loading draws from shared magnesium. Dissociation and loaded-site retirement return it. Loaded sites consume PEP in the pyruvate kinase reactions. |
| Two substrates compete for one enzyme | [PDE3A](../runs/contributions/bl_kin_pde3a.py) | cAMP and cGMP enter a common saturation denominator. At fixed enzyme and cAMP, raising cGMP lowers the requested cAMP flux. Products feed the existing AMP and GMP pools. |
| A protein can have multiple names | [DNAJC10 maturation](../runs/contributions/bl_ost_dnajc10.py) and [ERdj5 activity](../runs/contributions/l02_erp18.py) | Both products of the tracked glycan window can enter the same ERdj5 stock. Available ERdj5 and reduced glutathione govern how many disulfide-locked clients become eligible for disposal. The initial client pool is empty. |

## Choosing what to resolve

Configure the desired sets in a fresh construction **before** loading the contributions. Changing a set on an already assembled cell leaves the existing components in place.

- [`expression_sources.DETAILED`](../runs/expression_sources.py) replaces selected positive protein supplies with explicit messages and ribosome demand. Other positive sources can remain effective arrivals. An empty conditional source still needs a message or a drive. A biochemical route can be present with no initial flux.
- [`expression_sources.HEPATOCYTE`](../runs/expression_hepatocytes.py) uses relative hepatocyte RNA levels for eligible genes. It takes precedence over the nominal drive. The illustrative mapping is one U of available RNA per million nCPM, with the original whole-transcriptome denominator. An undetected or unmatched gene provides no input in this scenario. Neither observation proves absence of protein.
- Some cohorts, including PDE3A and DNAJC10, already use explicit translation independently of those sets. The supplied initial protein, current mRNA and engaged ribosomes are three different quantities.

Use a small selection of positive sources when studying competition. The original effective arrivals required no ribosomes. Replacing all arrivals together changes demand relative to a small shared supply. No tissue-specific balance follows from this choice.

## Units and interpretation

One U is an illustrative amount. The owner defines whether it counts molecules, chain equivalents or complete particles. A rate in U/T is an amount flux. A rate in inverse T is a hazard. A measured concentration becomes an amount only through the stated local scaling assumption.

The shared cell mixes evidence from different tissues and experimental systems. Imported quantities constrain a particular step. They do not calibrate every other process, compartment volume, start or cell-wide clock. Source identifiers, transfer assumptions and unresolved choices are recorded in the modules that use them.
