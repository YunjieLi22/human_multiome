# Hair cell pseudotime | Compare displayed genes against a separate reference export using PDF text.
import csv,subprocess
for l in ['IHC','OHC']:
    a='04_RNA_GAS_Motif/'+l
    b='tmp/TF04/'+l
    def names(p):return [r['display_gene'] for r in csv.DictReader(open(p+'/plot_data/gene_order.csv'))]
    g=names(a)
    print(l,len(g),g==names(b))
    for f in [a+'/RNA_GAS_Motif.pdf',b+'/UMAP_all.pdf','06_Final_figures/'+l+'/RNA_GAS_Motif.pdf']:
        text=subprocess.check_output(['pdftotext','-layout',f,'-']).decode()
        tags=[t for t in text.split() if t in g]
        print(f,len(tags),tags==g,set(g)-set(tags),'IRX2' in text)
