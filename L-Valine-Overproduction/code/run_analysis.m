function run_analysis(pythonExe, modelFile)
% Run the portable COBRApy analysis and export MATLAB figures.
% Example: run_analysis("python3") or run_analysis("C:\path\to\python.exe")
% Run from any directory after adding this code folder to the MATLAB path.

codeDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(codeDir);
if nargin < 1 || strlength(string(pythonExe)) == 0
    pythonExe = 'python';
end
if nargin < 2
    modelFile = fullfile(projectDir,'models','iJR904.xml');
end
assert(isfile(modelFile), 'Missing iJR904.xml; see models/README.md.');
resultDir = fullfile(projectDir,'rerun_results');
if ~isfolder(resultDir)
    mkdir(resultDir);
end
pythonFile = fullfile(codeDir,'complete_analysis.py');
command = sprintf('"%s" "%s" --model "%s" --out "%s"', ...
    pythonExe, pythonFile, modelFile, resultDir);
[status, output] = system(command);
fprintf('%s\n',output);
assert(status == 0,'Python failed. Check the output and your Python environment.');
plot_results(resultDir);
end
