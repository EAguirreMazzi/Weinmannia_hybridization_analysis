seed = -1
jobname = A00_SVDQ
seqfile = /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/BPP/populations.all_bpp_min6.txt
Imapfile = /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/BPP/imap_indiv.txt

#AOO analyis
# fixed number of species/populations
speciesdelimitation = 0 
# fixed species tree
speciestree = 0

#
species&tree = 16 boli tric maur tinc sorb auri faga hirt sp1 ovat lech subs reti cras bang yung
                  8537 8537 8537 8537 8537 8537 8537 8537 8537 8537 8537 8537 8537 8537 8537 8537
                  (((boli,tric),(maur,tinc)),(sorb,(((auri,faga),(hirt,sp1)),((ovat,(lech,subs)),(reti,(cras,(bang,yung)))))));

# unphased data for all  populations
phase =   1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1

#Use broad uninformative priors
# gamma(a, b) for theta (estimate theta)
thetaprior = gamma 2 2000 
# gamma(a, b) for root tau & Dirichlet(a) for other tau's
tauprior = gamma 2 2000 

# use sequence likelihood                  
usedata = 1
nloci = 8537

# do not remove sites with ambiguity data (Since im using RAD-loci) i lose a lot of data if use this option.
cleandata = 0    

# finetune for GBtj, GBspr, theta, tau, mix, locusrate, seqerr
finetune =  1

# MCMCsamples, locusrate, heredityscalars, genetrees, substitutionparams
print = 1 0 0 0

burnin = 25000              # Burn-in for MCMC
nsample = 1000000            # Post-burn-in samples
sampfreq = 10
