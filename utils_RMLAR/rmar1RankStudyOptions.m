function [ study ] = rmar1RankStudyOptions( variant )

% Returns the rank-adaptivity settings used for the manuscript figures.

assert( strcmp( variant, 'warmFixedRAR1x10' ), 'RankStudy:Variant', ...
    'Use the manuscript rank-study variant warmFixedRAR1x10.' );
study.variant = variant;
study.coarse_mode = 'fixed';
study.coarsest_solver = 'RAR1';
study.fixed_coarsest_iterations = 10;
study.solver = 'runRMAR1ErrXStudyStableRecursiveWarmStart';
end
