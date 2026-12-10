%% ----------------------------- Simulation Function -----------------------------
% Simulate point mutations in a nucleotide sequence over multiple replication
% cycles and track deleterious, neutral, and beneficial mutations in the
% NPC1-binding region.
%
% Mutation-type counts (del_mut, neu_mut, ben_mut) record ACCEPTED mutations
% only, i.e. mutations that survive selection, so they are comparable to the
% total mutation count and the fitness trajectory.
%
% Inputs
%   seq           1xN char array of nucleotides (A/C/G/T)
%   GP_length     N, length of seq
%   rep_cycles    number of replication cycles
%   mu            per-site mutation rate per cycle
%   bases         ['A','C','G','T']
%   sub_probs     4x4 substitution probabilities (rows = from, cols = to)
%   NPC1_sites    vector of nucleotide positions in the NPC1-binding region
%   s_binding     selection coefficient, deleterious NPC1-site mutation
%   s_neutral     selection coefficient, neutral mutation
%   s_benefit     selection coefficient, beneficial NPC1-site mutation
%   p_deleterious P(mutation in NPC1 site is deleterious)
%   p_neutral     P(mutation in NPC1 site is neutral)
%
% Outputs
%   total_mutations  accepted mutations in this replicate
%   spectrum         4x4 counts of accepted substitutions (from x to)
%   site_freq        1xN accepted mutations per position
%   time_series      1xrep_cycles cumulative accepted mutations
%   binding_fitness  1xrep_cycles relative NPC1 binding fitness
%   del_mut, neu_mut, ben_mut  accepted NPC1-site mutations by effect class

function [total_mutations, spectrum, site_freq, time_series, binding_fitness, del_mut, neu_mut, ben_mut] = ...
    simulate_mutations(seq, GP_length, rep_cycles, mu, bases, sub_probs, NPC1_sites, s_binding, s_neutral, s_benefit, p_deleterious, p_neutral)

    spectrum = zeros(4,4);              % Mutation spectrum matrix
    site_freq = zeros(1,GP_length);     % Mutation count per nucleotide
    time_series = zeros(1,rep_cycles);  % Cumulative mutations over cycles
    binding_fitness = zeros(1,rep_cycles); % NPC1 binding fitness
    total_mutations = 0;                % Total mutation counter

    % Accepted NPC1-region mutations, by effect class
    del_mut = 0;
    neu_mut = 0;
    ben_mut = 0;

    current_fitness = 1;                % Start with full NPC1 binding fitness

    % Logical lookup is much faster than calling ismember inside the loop
    in_NPC1 = false(1, GP_length);
    in_NPC1(NPC1_sites) = true;

    % Loop over replication cycles
    for t = 1:rep_cycles
        % Loop over each nucleotide
        for i = 1:GP_length
            if rand < mu % Mutation occurs
                old_idx = find(bases == seq(i));
                new_idx = randsample(1:4,1,true,sub_probs(old_idx,:));

                % Determine effect class of the mutation
                effect = 'outside';
                if in_NPC1(i)
                    r = rand;
                    if r < p_deleterious
                        s = s_binding;      % deleterious
                        effect = 'del';
                    elseif r < (p_deleterious + p_neutral)
                        s = s_neutral;      % neutral
                        effect = 'neu';
                    else
                        s = s_benefit;      % beneficial
                        effect = 'ben';
                    end
                else
                    s = s_neutral;          % outside NPC1 site: neutral
                end

                % Apply selection: mutation survives if random < exp(s)
                if rand <= exp(s)
                    seq(i) = bases(new_idx);          % Accept mutation
                    spectrum(old_idx,new_idx) = spectrum(old_idx,new_idx) + 1;
                    site_freq(i) = site_freq(i) + 1;
                    total_mutations = total_mutations + 1;
                    current_fitness = current_fitness * exp(s);

                    % Count only accepted NPC1-region mutations
                    switch effect
                        case 'del'
                            del_mut = del_mut + 1;
                        case 'neu'
                            neu_mut = neu_mut + 1;
                        case 'ben'
                            ben_mut = ben_mut + 1;
                    end
                end
            end
        end
        time_series(t) = total_mutations;     % Cumulative mutations at cycle t
        binding_fitness(t) = current_fitness; % Binding fitness at cycle t
    end
end
