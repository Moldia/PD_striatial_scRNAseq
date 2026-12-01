import fitz,re
for f in ['figures/20_amyloid/F25_thal_by_group.pdf','figures/20_amyloid/F26_amyloid_expression.pdf','figures/21_ventricle/F27_ventricle_niche.pdf','figures/response_figures/Response_Figure_14_classification_robustness.pdf']:
    t=''.join(p.get_text() for p in fitz.open(f)); print(f.split('/')[-1], t.count('E8'), re.findall(r'[A-F]\d+_(?:Caudate|Putamen)',t)[:4])
