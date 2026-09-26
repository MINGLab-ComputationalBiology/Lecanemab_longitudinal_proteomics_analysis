# GSEA workflows

Run each workflow from its script directory. Input files, dependencies, configuration, commands, and outputs are documented below.

| Workflow | Purpose | Instructions |
|---|---|---|
| Module GSEA | Analyze subgroup and continuous-interaction protein rankings using MEGENA modules. | [README](co-expression%20module%20geneset/README.md) |
| Interaction-effect GSEA | Analyze interaction effects only using MEGENA modules. | [README](functional%20protein%20gene%20set/interation/README.md) |
| GO BP subgroup GSEA | Analyze six subgroup rankings using native R fgsea and GO BP gene sets. | [README](functional%20protein%20gene%20set/subgroup/README.md) |
| HuMicA GSEA | Build microglial subtype gene sets, run GSEApy, and draw lollipop plots. | [README](microglia%20gsea/README.md) |

The workflows are independent. Module Sunburst plots require MEGENA and a module hierarchy table. Study data are not included.

Use matching input data, gene-set resources, and package versions to reproduce results. The native R GO BP workflow can produce different numerical results from the earlier GSEApy implementation; see its directory README for the statistical settings.
