using PhyloNetworks
using DataFrames
using CSV

function parsephylonetout(phylonet_out::String, mr::Int, outpath::String, prefix::String, writefiles::Bool=true, nruns::Int=10, mno::Int=50)
    # Read raw lines from PhyloNet output
    raw_lines = readlines(phylonet_out)
    
    # Find network sections
    start_nets = findall(x -> occursin("Results after run", x), raw_lines) .+ 3
    last_nets = start_nets .+ (mno - 1)
    
    # Extract network strings
    raw_nets = vcat([raw_lines[start_nets[run]:last_nets[run]] for run in 1:nruns]...)
    split_nets = split.(raw_nets, ": ")
    raw_nets_mat = reduce(vcat, permutedims.(split_nets))

    # Further split network strings
    
    raw_nets2 = split.(raw_nets_mat[:,3], "]")
    raw_nets2_mat = reduce(vcat, permutedims.(raw_nets2))
    
    # Create DataFrame
    nets_df = DataFrame(
        Likelihood = parse.(Float64, raw_nets_mat[:,1]),
        Topology = raw_nets_mat[:,2],
        Error = parse.(Float64, replace.(raw_nets2_mat[:,1], "[" => "")),
        Full_network_string = raw_nets2_mat[:,2],
        run = repeat(1:nruns, inner=mno)
     )
    # Calculate network properties
    nets_df.analysis_id .= prefix
    networks = readmultinewick(nets_df.Full_network_string)
    nets_df.network_level = [getlevel(x) for x in networks]
    nets_df.number_reticulations = [x.numhybrids for x in networks]
    

    # Export dataframe results if requested
    if writefiles
        # Save all networks data
        CSV.write(joinpath(outpath, prefix * "_allNetsDF.txt"), nets_df, delim='\t', header=true)
                # Save best level-1 networks
    end
  
    return (
        nets_df = nets_df
    )
end





function readmultinewickkeeplevel1(file, outgroup)
  multinetworks = readmultinewick(file,false)
  [rootatnode!(x, outgroup) for x in multinetworks]
  level = [getlevel(x) for x in multinetworks]
  i = level .< 2
  if sum(i) .< 1 
    print("No level one networks where found")
  else
    return multinetworks[i]
  end
end