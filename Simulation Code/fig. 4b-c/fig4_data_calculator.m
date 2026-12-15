%%=========================================================================
% This code was written by Thomas J. Sheehan, MIT 2026
% Copyright MIT 2026
% This code corresponds to the manuscript "Analysis of Transient Microscopy
% Data in Reciprocal Space" which can be found at 
% https://arxiv.org/abs/2610.23756
%%=========================================================================

load("solved_data_sets.mat",  "puredatasets");
Mag = 495; % magnification factor
posdiffs = squeeze(puredatasets(1, end, end-5:end-4) - puredatasets(1, 1, end-5:end-4));
if posdiffs(1) ~= 0
    pos_vec = puredatasets(1, :, end-5) ./ 1000000; % unit of mm, horizontal is "-4"
    pos_center = (puredatasets(1, 1, end-5) + puredatasets(1, end, end-5))/2e6; % unit of mm
else
    pos_vec = puredatasets(1,:, end-4) ./ 1000000; % unit of mm, horizontal is "-4"
    pos_center = (puredatasets(1,1, end-4) + puredatasets(1,end, end-4))/2e6; % unit of mm
end
pos = squeeze(pos_vec - pos_center);
pos_cor = pos / Mag * 1000000; % unit of nm

cutoff_ind_lens = floor(length(pos_cor)/2);
middle_ind = ceil(length(pos_cor)/2);
ntrials = 1000;
msds_stds = zeros(length(cutoff_ind_lens),3);
msds_means = zeros(length(cutoff_ind_lens),3);
cutoff_lens = zeros(cutoff_ind_lens,1);

peak_snr = 30;
bkg_avg = 1;


rng("default")
init_profs = puredatasets(:, :, 1);
later_profs = puredatasets(:, :, 101);

for i = 1:3
    init_profs(i, :) = init_profs(i, :) ./max(init_profs(i, :), [], "all").*peak_snr.^2;
    later_profs(i, :) = later_profs(i, :) ./max(init_profs(i, :), [], "all").*peak_snr.^2;

end
random_profs_orig = repmat(init_profs, [1 1 ntrials]);
random_profs_orig = poissrnd(random_profs_orig);
random_profs_orig = round(random_profs_orig) + poissrnd(bkg_avg, size(random_profs_orig));

random_profs_later = repmat(later_profs, [1 1 ntrials]);
random_profs_later = poissrnd(random_profs_later);
random_profs_later = round(random_profs_later) + poissrnd(bkg_avg, size(random_profs_later));


for i = 1:cutoff_ind_lens
    pos_trunc = pos_cor(middle_ind - i: middle_ind + i);
    cutoff_lens(i) = max(pos_trunc) - min(pos_trunc);
    profs_trunc_orig = random_profs_orig(:,middle_ind - i: middle_ind + i, :);
    profs_trunc_later = random_profs_later(:,middle_ind - i: middle_ind + i, :);
    bkg_average = ones(size(pos_trunc)) * bkg_avg;
    back_sd = sum(pos_trunc.^2 .* bkg_avg);
    back_cts = sum(bkg_average);
    for j = 1:3
        vars_ests_orig = (sum((pos_trunc).^2 .* profs_trunc_orig(j, :, :), 2) - back_sd)./(sum(profs_trunc_orig(j, :, :), 2) - back_cts );
        vars_ests_later = (sum((pos_trunc).^2 .* profs_trunc_later(j, :, :), 2) - back_sd)./(sum(profs_trunc_later(j, :, :), 2) - back_cts );

        msds = vars_ests_later - vars_ests_orig;
        msds_stds(i,j) =  std(msds, [], 3);
        msds_means(i,j) = mean(msds, 3);
    end
end
%%
save("4c_data.mat", "msds_stds", "msds_means", "cutoff_lens", "ntrials", "pos_cor")