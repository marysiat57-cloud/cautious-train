nextflow.enable.types = true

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

output{
    merge {}
    tree {}
}

