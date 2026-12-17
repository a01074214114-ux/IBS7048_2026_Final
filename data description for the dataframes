exam_data.rds is a named R list.

	d$counts     	Integer read counts. Rows are samples and columns are ASVs.
	d$metadata   	Row names are sample IDs. Each mouse provides one sample.
                 	diet is Control (standard diet) or Fiber (high-fiber diet).
                 	batch is the DNA extraction batch, A or B.
	d$taxonomy   	Row names are ASV IDs. The six ranks run from Kingdom to
			Genus. A missing genus (NA) means unresolved classification.
                 	Each ASV has a Family assignment.

asv.fasta contains one unaligned 16S rRNA gene V4 sequence per ASV. FASTA
headers are ASV IDs. Check the IDs before matching objects. Their order varies.
An observed zero means zero reads assigned to that ASV in that library.
Sequencing depth is the sum of ASV counts in a sample.

Data origin

	The sample IDs, diets, batches and read counts were simulated for this exam.

Background on the source sequences and the mothur MiSeq SOP data

	https://benjjneb.github.io/dada2/tutorial.html

You may include these two data files and this note in your exam repository.
