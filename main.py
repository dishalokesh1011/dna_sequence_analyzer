dna=input('enter the dna sequence:')
dna=dna.upper()
dna=dna.replace(' ','')
if not dna:
    print('DNA sequence cannot be empty')
    raise SystemExit
invalid_bases=[]
for base in dna:
    if base not in 'ATGC':
        if base not in invalid_bases:
           invalid_bases.append(base)
if invalid_bases:
    print('invalid characters:',invalid_bases)
    raise SystemExit
print('DNA sequence:',dna)
print('length of the given dna sequence:',len(dna))
print('A:',dna.count('A'))
print('T:',dna.count('T'))
print('C:',dna.count('C'))
print('G:',dna.count('G'))
print('perc of A:',(dna.count('A')/len(dna))*100)
print('perc of T:',(dna.count('T')/len(dna))*100)
print('perc of G:',(dna.count('G')/len(dna))*100)
print('perc of C:',(dna.count('C')/len(dna))*100)
print('perc of C and g:',((dna.count('C')+dna.count('G'))/len(dna))*100)
print('perc of A and T:',((dna.count('A')+dna.count('T'))/len(dna))*100)
if all(base in 'ATGC' for base in dna):
    print('the given dna sequence is valid')
else:
    print('the given dna sequence is invalid')
complement=''
for base in dna:
    if base=='A':
        complement+='T'
    elif base=='T': 
        complement+='A'
    elif base=='G':
        complement+='C'
    elif base=='C':
        complement+='G'
print('complementary dna:',complement)
print('reverse complement:',complement[::-1])
mrna=''
for base in dna :
    if base=='A':
        mrna+='U'
    elif base=='T':
        mrna+='A'
    elif base=='G':
        mrna+='C'
    elif base=='C':
        mrna+='G'
print('mrna:',mrna)
codon_table = {
    'UUU':'Phe', 'UUC':'Phe',
    'UUA':'Leu', 'UUG':'Leu',
    'UCU':'Ser', 'UCC':'Ser', 'UCA':'Ser', 'UCG':'Ser',
    'UAU':'Tyr', 'UAC':'Tyr',
    'UAA':'STOP', 'UAG':'STOP',
    'UGU':'Cys', 'UGC':'Cys',
    'UGA':'STOP', 'UGG':'Trp',
    'CUU':'Leu', 'CUC':'Leu', 'CUA':'Leu', 'CUG':'Leu',
    'CCU':'Pro', 'CCC':'Pro', 'CCA':'Pro', 'CCG':'Pro',
    'CAU':'His', 'CAC':'His', 'CAA':'Gln', 'CAG':'Gln',
    'CGU':'Arg', 'CGC':'Arg', 'CGA':'Arg', 'CGG':'Arg',
    'AUU':'Ile', 'AUC':'Ile', 'AUA':'Ile', 'AUG':'Met',
    'ACU':'Thr', 'ACC':'Thr', 'ACA':'Thr', 'ACG':'Thr',
    'AAU':'Asn', 'AAC':'Asn', 'AAA':'Lys', 'AAG':'Lys',
    'AGU':'Ser', 'AGC':'Ser', 'AGA':'Arg', 'AGG':'Arg',
    'GUU':'Val', 'GUC':'Val', 'GUA':'Val', 'GUG':'Val',
    'GCU':'Ala', 'GCC':'Ala', 'GCA':'Ala', 'GCG':'Ala',
    'GAU':'Asp', 'GAC':'Asp', 'GAA':'Glu', 'GAG':'Glu',
    'GGU':'Gly', 'GGC':'Gly', 'GGA':'Gly', 'GGG':'Gly'
}

protein = ''

for i in range(0, len(mrna)-2, 3):
    codon = mrna[i:i+3]
    protein += codon_table[codon] + ' '

print('protein:', protein)
a=0
t=0
g=0
c=0
for base in dna:
    if base =='A':
        a+=1
    elif base =='T':
        t+=1
    elif base =='G':
        g+=1
    elif base =='C':
        c+=1
print('the count od bases in dna')
print('A:',a,  'T:',t,  'G:',g,  'C:',c)
motif=input('enter a dna motif to search:').upper()
if motif in dna:
    print('motif found!')
    print('position:',dna.find(motif))
else:
    print('motif not found')
print('no of occurrences:',dna.count(motif))
start=dna.find('ATG')
stop_codons=['TAA','TAG','TGA']
position=-1
if start!=-1:
    print('start codon found!')
    print('start position:',start)
    stop_found=[]

    for pos in range(start+3,len(dna)-2,3):
      codon=dna[pos:pos+3]
      if codon in stop_codons:
          stop_found.append((pos,codon))
    if stop_found:
        position,stop_codon=min(stop_found)
        print('stop codon found:',stop_codon)
        print('stop position:',position)
    else:
        print('no stop codon found')
else:
    print('np start codon found')
       
if start!=-1 and position!=-1:
    orf=dna[start:position+3]
    print('orf:',orf)
    print('orf length:',len(orf))
    protein_orf=''
    orf_mrna=orf.replace('T','U')
    for i in range(0,len(orf_mrna),3):
        codon=orf_mrna[i:i+3]
        if codon in codon_table:
           protein_orf+=codon_table[codon]+''
    print('orf protein: ',protein_orf)
    if len(orf)%3==0:
        print('orf is in a complete reading frame')
    else:
        print('orf is not in a complete reading frame')
else:
    print('no start or position codon is found!')  
start_positions=[]
for i in range(len(dna)):
    if dna[i:i+3]=='ATG':
        start_positions.append(i)
longest_orf=''
for start in start_positions:
    for i in range(start+3,len(dna),3):
        codon=dna[i:i+3]
        if codon in['TAA','TAG','TGA']:
            current_orf=dna[start:i+3]
            if len(current_orf)>len (longest_orf):
                longest_orf=current_orf
            break
print('longest orf:',longest_orf)
print('longest orf length:',len(longest_orf))  
gc_count=dna.count('G')+ dna.count('C')
at_count=dna.count('A')+dna.count('T') 
gc_percent=(gc_count/len(dna))*100
at_percent=(at_count/len(dna))*100
print('gc content:',gc_percent,'%')  
print('at content:',at_percent,'%')
if gc_percent>at_percent:
    print('dna is gc-rich')
elif at_percent>gc_percent:
    print('dna is at-rich')
else:
    print('dna has equal gc and at content')
dna2=input('enter the second dna sequence:')
dna2=dna2.upper()
dna2=dna2.replace(' ','')
if not dna2:
    print('second DNA sequence cannot be empty')
    raise SystemExit
invalid_bases2=[]
for base in dna2:
    if base not in 'ATGC':
        if base not in invalid_bases2:
            invalid_bases2.append(base)
if invalid_bases2:
    print('invalid characters in second DNA:',invalid_bases2)
    raise SystemExit
print('second dna sequence:',dna2)
print('length of second dna:',len(dna2))
matches=0
differences=0
for i in range(min(len(dna),len(dna2))):
    if dna[i]==dna2[i]:
        matches+=1
    else:
        differences+=1
        print('position:',i+1,'dna1:',dna[i],'-> dna2:',dna2[i])
        codon_start=(i//3)*3
        codon1=dna[codon_start:codon_start+3]
        codon2=dna2[codon_start:codon_start+3]
        print('codon1:',codon1)
        print('codon2:',codon2)
        mrna_codon1=codon1.replace('T','U')
        mrna_codon2=codon2.replace('T','U')
        mrna_codon1 = codon1.replace('T','U')
        mrna_codon2 = codon2.replace('T','U')

        aa1 = codon_table.get(mrna_codon1, 'Incomplete codon')
        aa2 = codon_table.get(mrna_codon2, 'Incomplete codon')

        print('amino acid 1:', aa1)
        print('amino acid 2:', aa2)

        if aa1 != 'Incomplete codon' and aa2 != 'Incomplete codon':
          if aa1 == aa2:
            print('mutation type: synonymous')
          elif aa2 == 'STOP':
            print('mutation type: nonsense')
          elif aa1 == 'STOP':
            print('mutation type: stop-loss')
          else:
            print('mutation type: missense')
print('matching bases:',matches)
print('different bases:',differences)
if len(dna)!=len(dna2):
    print('dna sequence have different lengths')
total_compared=max(len(dna),len(dna2))
if total_compared>0:
    similarity=(matches/total_compared)*100
    print('dna similarity:',similarity,'%') 
