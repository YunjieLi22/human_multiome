# A Spatial Multi-Omic Atlas of the Human Fetal Cochlea Reveals the Regulatory Logic for Spatial Patterning

In order to discover the principles governing mammalian cochlear development, we constructed a spatio-cellular atlas of the developing human fetal cochlea (10-17 post-conceptual weeks), integrating spatial transcriptomics, single-nucleus/cell RNA-seq, and chromatin accessibility profiling (167,450 nuclei; 159,272 cells). The atlas reveals region-specific cell organization shaped by distinct gene regulatory networks and cis-regulatory elements. We identify spatially restricted regulators and human-specific transcription factors orchestrating sensory epithelial patterning and hair cell differentiation. Furthermore, distinct mesenchymal populations establish specialized niches that mediate niche-specific ligand-receptor interactions. Integration with spatial maps of congenital hearing loss reveals cell type-specific regulatory elements underlying topographic disease susceptibility. Together, these findings define regulatory principles of human cochlear development.


## Preamable
- This directory contains illustration of the overall workflow of creating human fetal cochlear cell atlas and figures generation
- Samples of the sequencing data were all from human cochleae out of PCW10-11, PCW14 and PCW16-17.
- All the scripts were runned on R.4.4.1, R.4.5.1, R.5.1.0 and Linux, unless specially mentioned.
- Code contributors: Yunjie Li, Haiyang Wang, Yu Dong and Li Tao.

## Data resources

| Data | Resource |
| :--- | :--- |
| **Raw sequencing data** | NGDC GSA-Human — [HRA](链接) |
| **Processed data** | NGDC OMIX — [OMIX025628](https://ngdc.cncb.ac.cn/omix/release/OMIX025628), [OMIX025656](https://ngdc.cncb.ac.cn/omix/release/OMIX025656), [OMIX025657](https://ngdc.cncb.ac.cn/omix/release/OMIX025657), [OMIX025660](https://ngdc.cncb.ac.cn/omix/release/OMIX025660), [OMIX025661](https://ngdc.cncb.ac.cn/omix/release/OMIX025661), [OMIX025625](https://ngdc.cncb.ac.cn/omix/release/OMIX025625) |
| **Interactive atlas** | HIEMOA Web Portal — [Visit portal](链接) |


## Citation

If you refer code or data from this repository, please cite:


## Usage Notes
- Dependencies: Ensure all required R packages (e.g., Seurat, Signac) and Python libraries (e.g., scanpy, pySCENIC+) are installed before execution.
- Input Data: The pipeline is designed to start from processed count matrices (for scRNA-seq and snRNA-seq) and fragment files (for snATAC-seq). Raw FASTQ files require separate alignment and counting steps not included here.
- Customization: Parameters for filtering, integration, and analysis thresholds may need adjustment for different datasets. Key parameters are defined within the scripts.

## Contact

For any questions related to the study or data access, please contact the corresponding authors:
 - Wenyan Li — [ wenyan_li@fudan.edu.cn](mailto:wenyan_li@fudan.edu.cn)
 - Mingyu Xia — [xiamy17@fudan.edu.cn](mailto:xiamy17@fudan.edu.cn)
 - Yunjie Li — [yunjieli23@m.fudan.edu.cn](mailto:yunjieli23@m.fudan.edu.cn)
 - Haiyang Wang — [haiyang_wang@fudan.edu.cn](mailto:haiyang_wang@fudan.edu.cn)
 - Yu Dong — [dy1520177@163.com](mailto:dy1520177@163.com)
 - Li Tao — [ltao24@m.fudan.edu.cn](mailto:ltao24@m.fudan.edu.cn)





