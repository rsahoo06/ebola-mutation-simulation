%% EBOV GP Mutation Simulation
% Rishika Sahoo
%
% Simulates random point mutations in the Ebola virus glycoprotein (GP)
% sequence as a function of nanobody (Nanosota-EB1) concentration. The model
% applies single-nucleotide substitutions over multiple replication cycles and
% quantifies mutation burden, substitution spectrum, site-level mutation
% frequency, and NPC1 binding fitness.
%
% Usage: open this file in MATLAB and press Run (from any folder).
% Requires: Statistics and Machine Learning Toolbox (randsample).
% Outputs: PNG figures saved to ../results/figures/ and
%          ../results/simulation_results.mat

clear; clc; close all;
rng(1); % Fixed seed so results are reproducible

%% ----------------------------- Paths -----------------------------
src_dir  = fileparts(mfilename('fullpath'));
root_dir = fileparts(src_dir);
fig_dir  = fullfile(root_dir, 'results', 'figures');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
addpath(src_dir);

%% ----------------------------- Load sequence -----------------------------
% EBOV GP nucleotide sequence from NCBI Reference Sequence NC_002549.1
% (stored in data/NC_002549.1_GP.fasta; DNA alphabet, T instead of U).
fasta_file = fullfile(root_dir, 'data', 'NC_002549.1_GP.fasta');
raw   = splitlines(string(fileread(fasta_file)));
raw   = raw(~startsWith(raw, ">") & strlength(raw) > 0);
seq   = upper(char(strjoin(raw, "")));
seq   = seq(:).';                               % ensure 1xN char row
assert(all(ismember(seq, 'ACGT')), 'Sequence contains non-ACGT characters.');

GP_length = length(seq);          % Length of sequence (nt)
fprintf('Loaded sequence: %d nt\n', GP_length);

%% ----------------------------- Variable Definitions -----------------------------
rep_cycles = 50;                  % Number of replication cycles
n_reps = 100;                     % Replicate simulations per nanobody concentration
nano_conc = 0:10:110;             % Nanobody concentrations tested (ng/mL)

base_mut_rate = 1e-5;             % Baseline per-site mutation rate (mut/site/cycle)
alpha = 1;                        % Scaling factor for nanobody effect

bases = ['A','C','G','T'];        % Possible nucleotide bases

% Substitution probability matrix. Rows = original base, columns = new base.
sub_probs = [
  0.00, 0.15, 0.70, 0.15;   % A -> {A,C,G,T}  (A->G elevated, ADAR-like)
  0.10, 0.00, 0.05, 0.85;   % C -> {A,C,G,T}  (C->T strongly elevated, APOBEC-like)
  0.70, 0.10, 0.00, 0.20;   % G -> {A,C,G,T}  (G->A transition common)
  0.15, 0.70, 0.15, 0.00;   % T -> {A,C,G,T}  (T->C transition common)
];

% NPC1-binding region, defined as a nucleotide window on the sequence above.
% NOTE: positions are indices into the loaded sequence (not CDS-relative) and
% were derived from amino acids 430-600 x 3. Verify this window against the
% structural definition of the NPC1-binding site (Wang et al., 2016) before
% interpreting region-specific results.
NPC1_start = 430*3;               % = 1290
NPC1_end   = 600*3;               % = 1800
NPC1_sites = NPC1_start:NPC1_end;
assert(NPC1_end <= GP_length, 'NPC1 window extends past the sequence.');

% Selection coefficients
s_binding = -0.5;   % Deleterious mutation in NPC1-binding site
s_neutral = 0.0;    % Neutral mutation
s_benefit = 0.1;    % Rare beneficial mutation

% Effect-class probabilities for a mutation in the NPC1 site
p_deleterious = 0.8;
p_neutral     = 0.15;             % remainder (0.05) is beneficial

n_conc = length(nano_conc);

%% ----------------------------- Preallocate Output Variables -----------------------------
mean_mutations    = zeros(n_conc,1);        % Mean mutations per genome
std_mutations     = zeros(n_conc,1);        % SD across replicates
mutation_spectrum = zeros(n_conc,4,4);      % Summed substitution counts
site_freq         = zeros(n_conc,GP_length);% Mutations per nucleotide position
time_series       = zeros(n_conc,rep_cycles);% Mean cumulative mutations
binding_fitness   = zeros(n_conc,rep_cycles);% Mean NPC1 binding fitness
del_mut_count     = zeros(1,n_conc);        % Mean accepted deleterious NPC1 mutations
neu_mut_count     = zeros(1,n_conc);        % Mean accepted neutral NPC1 mutations
ben_mut_count     = zeros(1,n_conc);        % Mean accepted beneficial NPC1 mutations

%% ----------------------------- Run Simulation -----------------------------
for c = 1:n_conc
    mu = base_mut_rate * (1 + alpha * nano_conc(c)); % Mutation rate scales with nanobody pressure

    total_muts = zeros(n_reps,1);
    bf_accum   = zeros(n_reps, rep_cycles);
    del_accum  = zeros(n_reps,1);
    neu_accum  = zeros(n_reps,1);
    ben_accum  = zeros(n_reps,1);

    for r = 1:n_reps
        [total_muts(r), spectrum, sites, ts, bf, del_mut, neu_mut, ben_mut] = ...
            simulate_mutations(seq, GP_length, rep_cycles, mu, bases, sub_probs, NPC1_sites, ...
            s_binding, s_neutral, s_benefit, p_deleterious, p_neutral);

        mutation_spectrum(c,:,:) = squeeze(mutation_spectrum(c,:,:)) + spectrum;
        site_freq(c,:)   = site_freq(c,:) + sites;
        time_series(c,:) = time_series(c,:) + ts;
        bf_accum(r,:)    = bf;
        del_accum(r) = del_mut;
        neu_accum(r) = neu_mut;
        ben_accum(r) = ben_mut;
    end

    % Average over replicates
    mean_mutations(c)    = mean(total_muts);
    std_mutations(c)     = std(total_muts);
    time_series(c,:)     = time_series(c,:) / n_reps;
    binding_fitness(c,:) = mean(bf_accum,1);
    del_mut_count(c) = mean(del_accum);
    neu_mut_count(c) = mean(neu_accum);
    ben_mut_count(c) = mean(ben_accum);

    fprintf('Concentration %3d ng/mL done (mu = %.2e)\n', nano_conc(c), mu);
end

save(fullfile(root_dir, 'results', 'simulation_results.mat'), ...
    'nano_conc', 'mean_mutations', 'std_mutations', 'mutation_spectrum', ...
    'site_freq', 'time_series', 'binding_fitness', ...
    'del_mut_count', 'neu_mut_count', 'ben_mut_count');

%% ----------------------------- Figure 1: Cumulative mutations over time -----------------------------
f = figure;
plot(time_series','LineWidth',1.2);
xlabel('Replication cycle');
ylabel('Cumulative mutations');
title('Mutation accumulation over time');
legend(string(nano_conc) + " ng/mL",'Location','northwest');
grid on;
save_fig(f, fig_dir, 'fig1_mutation_accumulation.png');

%% ----------------------------- Figure 2: Mutation spectrum -----------------------------
% Share of accepted mutations by substitution type (original -> new base),
% at the lowest and highest nanobody concentrations.
f = figure;
pairs = [1 2; 1 3; 1 4; 2 1; 2 3; 2 4; 3 1; 3 2; 3 4; 4 1; 4 2; 4 3];
sub_labels = strings(1, size(pairs,1));
for j = 1:size(pairs,1)
    sub_labels(j) = string(bases(pairs(j,1))) + "->" + string(bases(pairs(j,2)));
end
conc_idx = [1 n_conc];
spec_pct = zeros(2, size(pairs,1));
for k = 1:2
    S = squeeze(mutation_spectrum(conc_idx(k),:,:));
    tot = sum(S(:));
    for j = 1:size(pairs,1)
        spec_pct(k,j) = 100 * S(pairs(j,1), pairs(j,2)) / tot;
    end
end
bar(categorical(sub_labels, sub_labels), spec_pct');
xlabel('Substitution type');
ylabel('% of accepted mutations');
title('Mutation spectrum at low and high nanobody concentration');
legend(sprintf('%d ng/mL', nano_conc(1)), sprintf('%d ng/mL', nano_conc(end)), 'Location', 'northwest');
grid on;
save_fig(f, fig_dir, 'fig2_mutation_spectrum.png');

%% ----------------------------- Figure 3: Heatmap -----------------------------
f = figure;
imagesc(site_freq);
xlabel('GP nucleotide position');
yticks(1:n_conc);
yticklabels(string(nano_conc) + " ng/mL");
ylabel('Nanobody concentration');
title('Mutation frequency by site and nanobody concentration');
colorbar;
save_fig(f, fig_dir, 'fig3_site_heatmap.png');

%% ----------------------------- Figure 4: NPC1 binding fitness -----------------------------
f = figure;
plot(nano_conc, binding_fitness(:,end), '-o','LineWidth',1.5);
xlabel('Nanobody concentration (ng/mL)');
ylabel('Relative NPC1 binding fitness');
title('NPC1 binding fitness vs nanobody concentration');
grid on;
save_fig(f, fig_dir, 'fig4_npc1_binding_fitness.png');

%% ----------------------------- Figure 5: NPC1 mutation types -----------------------------
f = figure;
bar(nano_conc, [del_mut_count', neu_mut_count', ben_mut_count'], 'stacked');
xlabel('Nanobody concentration (ng/mL)');
ylabel('Accepted mutations per genome');
title('Deleterious, neutral, and beneficial NPC1-region mutations');
legend({'Deleterious','Neutral','Beneficial'}, 'Location','northwest');
grid on;
save_fig(f, fig_dir, 'fig5_npc1_mutation_types.png');

%% ----------------------------- Supplementary: Mutation burden -----------------------------
f = figure;
errorbar(nano_conc, mean_mutations, std_mutations, '-o','LineWidth',1.5);
xlabel('Nanobody concentration (ng/mL)');
ylabel('Mean mutations per genome');
title('Mutation burden vs nanobody concentration');
grid on;
save_fig(f, fig_dir, 'figS1_mutation_burden.png');

%% ----------------------------- Helper -----------------------------
function save_fig(f, folder, name)
    exportgraphics(f, fullfile(folder, name), 'Resolution', 200);
end
