# Enrichment workflows

These workflows are independent. Run commands from the selected child directory, where its README lists inputs, dependencies, configuration, commands, and outputs.

- [Interaction effects](interation/README.md): interaction-only GSEA using MEGENA modules and Sunburst plots. Requires interaction statistics, module membership, and a module hierarchy for plotting.
- [Subgroup GO BP](subgroup/README.md): native R fgsea using six subgroup rankings and a GO BP GMT file; exports enrichment tables.

The `interation` workflow uses module gene sets; the `subgroup` workflow uses GO BP gene sets.
