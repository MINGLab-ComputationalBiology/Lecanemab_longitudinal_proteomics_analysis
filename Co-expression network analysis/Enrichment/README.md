# Module enrichment workflows

Run each workflow from its own directory. Required inputs, R dependencies, output paths, and commands are documented in the linked README files.

- [Allen cell-type enrichment](celltype/README.md): module membership, measured background, atlas markers, and cell-type Sunburst plots.
- [HuMicA subtype enrichment](Microglia%20subtype/README.md): module marker enrichment and subtype Sunburst plots. Run Allen cell-type enrichment first and supply its annotation CSV.
- [Functional enrichment](Functional%20enrichment/README.md): GO BP/GO Slim enrichment followed by annotation Sunburst plots; independent of the cell-type workflows.

Construct the MEGENA modules before these analyses. Use matching module identifiers, background proteins, and hierarchy tables throughout.
