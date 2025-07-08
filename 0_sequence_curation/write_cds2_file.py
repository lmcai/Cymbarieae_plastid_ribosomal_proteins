from Bio import SeqIO
import os,re

pattern = r'\[gene=([^\]]+)\]'

for f in files:
	sp=f.split('.')[0]
	recs = SeqIO.parse(f,'fasta')
	for rec in recs:
		desc_text=rec.description
		match = re.search(pattern, desc_text)
		if match:gene = match.group(1)
		else:print('cannot find gene name for '+rec.id)
		try:
			out=open(gene+'.fas','a')
			d=out.write('>'+sp+'\n')
			d=out.write(str(rec.seq)+'\n')
			out.close()
		except:
			out=open(gene+'.fas','w')
			d=out.write('>'+sp+'\n')
			d=out.write(str(rec.seq)+'\n')
			out.close()


