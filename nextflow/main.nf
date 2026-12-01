//MLST pipeline for Staphylococcus aureus genome assemblies
//blastn -> filtres -> mlst -> mergeres -> unique -> tree

nextflow.enable.types = true

// Process blastn: for each genome perform a nucleotide BLAST search using:
// - a single-sequence FASTA query file (allele no. 1 of one MLST gene)
// - a multiple-sequence FASTA file (one staphylococcal genome assembly contigs)
// Uncompress the gzipped genome assembly file and redirect the output
// to blastn's stdin while asking blastn to read the subject FASTA sequence
// from that stream ('-' instead of a subject file path)

process blastn {
    container "${projectDir}/images/powb-blast.sif"
    
    input:
        cols: String
        record( query: Path, asmid: String, subj: Path )
    
    output:
        record( asmid: asmid, blout: file("blastn_${asmid}.tsv") )
    
    script:
        """gunzip -c $subj |                    \
           blastn -evalue  0.01                 \
                  -outfmt  "6 ${cols}"          \
                  -query   $query               \
                  -subject -                    \
                  -out     blastn_${asmid}.tsv
        """
}

// Process filtres: for each search retain 100% query coverage hits (alignments)
// of the same length as the query sequence (gapless alignment)

process filtres {
    container "${projectDir}/images/powb-python.sif"
    
    input:
        cols: String
        qcovs: Integer
        record( asmid: String, blout: Path )
    
    output:
        record(asmid: asmid, fout: file("filter_${asmid}.tsv"))
    
    script:
        """filter.py                       \
           --qcovs   ${qcovs}              \
           --cols   "${cols}"              \
           --input   $blout                \
           --output  filter_${asmid}.tsv
        """
}

// Process mlst: perform MLST analysis, one genome at a time.
// The allele sequences found in the genome are looked up in the PubMLST
// database files to get the allele numbers and then the sequence type (ST)

process mlst{
    container "${projectDir}/images/powb-python.sif"
    
    input:
        alleles: String
        db: String
        record( asmid: String, fout: Path )
    
    output:
        file("mlst_${asmid}.tsv")
    
    script:
        """mlst.py --asmid $asmid --allelesdb $alleles --mlstdb $db \
           --alleles $fout --output mlst_${asmid}.tsv
        """
}

// Process mergeres: join the MLST results of all genomes into one file
// using a short Groove script (no wildcards left in the output: one file)

process mergeres {
    input:
        paths: List<Path>
    
    output:
        file('merged.tsv')
    
    exec:
        def merged = task.workDir.resolve('merged.tsv')
        
        def header = paths.first().readLines().first()
        merged << header + '\n'
        
        paths.each { path ->
            def lines = path.readLines()
            if ( lines.size() > 1 ) {
                merged << lines.tail().join('\n') + '\n'
            }
        }
}

// Process uniquep: from the merged MLST results extract unique merged MLST loci
// sequences (i.e., one sequence per ST) to a FASTA file (it serves as an MSA)

process uniquep {
    container "${projectDir}/images/powb-python.sif"
    input:
        input: Path
    
    output:
        file('unique.tsv')
    
    script:
        """unique.py --input $input --output unique.tsv
        """
}

// Process tree: take the merged MLST results and the extracted merged MLST loci
// sequences, and then compute and visualise a phylogenetic tree (NJ tree)
// together with the number of genomes per ST

process tree {
    container "${projectDir}/images/powb-python.sif"
    input:
        merg: Path
        seqs: Path
    
    output:
        record(nwick: file('tree.newick'), vis: file('tree.png'))
    
    script:
        """tree.py --mlst $merg --seqs $seqs \
           --outtree tree.newick --outvis tree.png
        """
}

// Main part of the workflow defines cols used in processes, than creates channels, which are used by processes.
// Publish part specifies which channels output will be published for user 

workflow {
    main:
        def cols = 'qseqid qlen sseqid length qcovs pident evalue sseq'
        
        col_ch = channel.value(cols)
        cov_ch = channel.value(params.qcovs)
        q_ch   = channel.fromPath(params.query)
        s_ch   = channel.fromPath(params.genomesDir + "/*.fna.gz")
        db_ch  = channel.value(params.db)
        all_ch = channel.value(params.alleles)
        
        asm_s_ch = s_ch.map { path ->
            def asmid = (path.name =~ /(.+)\.fna/)[0][1]
            record( asmid: asmid, subj: path )
        }
        in_ch = q_ch.combine(asm_s_ch)
        .map { query, rec ->
            record( query: query, asmid: rec.asmid, subj: rec.subj )
        }
        
        blout_ch = blastn(col_ch, in_ch).filter { rec -> rec.blout.size() > 0 }
        fout_ch  = filtres(col_ch, cov_ch, blout_ch)
        
        mout_ch = mlst(all_ch, db_ch, fout_ch)
        merge_ch = mergeres( mout_ch.collect().map{
            it -> it.toList()}
        )
        
        uniq_ch = uniquep(merge_ch)
        tree_ch = tree(merge_ch, uniq_ch)
        
    publish:
        merge = merge_ch
        tree = tree_ch
}

// Output publishes specifed channels

output{
    merge {}
    tree {}
}

