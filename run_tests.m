function results = run_tests()
% RUN_TESTS Run the regression tests in tests/ and print a summary.
%
%   run_tests      from the project folder, or without the desktop
%   matlab -batch "rehash toolboxreset; run_tests"
%                  (exits with an error if any test fails)
%   About 30 seconds. See tests/test_noma_isac.m for what is covered.
    root = fileparts(mfilename('fullpath'));
    addpath(root);
    rehash toolboxreset;
    results = runtests(fullfile(root, 'tests'));
    disp(table(results));
    fprintf('%d passed, %d failed, %d incomplete (%.0f s)\n', nnz([results.Passed]), ...
        nnz([results.Failed]), nnz([results.Incomplete]), sum([results.Duration]));
    if any([results.Failed]) || any([results.Incomplete])
        error('run_tests:Failed', 'Some tests failed.');
    end
    if nargout == 0
        clear results
    end
end
