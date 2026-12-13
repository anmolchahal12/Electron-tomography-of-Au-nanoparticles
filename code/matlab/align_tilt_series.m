%%%%%%%%%%%%%%%% Alignment Example %%%%%%%%%%%%%%%%%%%%%
% This is an example for projection matching alignment %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear
close all
clear classes

torealRoot = getenv('TOREAL_ROOT');
if ~isempty(torealRoot)
    addpath(genpath(torealRoot));
else
    warning('Set TOREAL_ROOT to the folder containing the toreal-kormilina MATLAB toolbox.');
end

%% Definition of Files and Tilt angles
repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
filename = fullfile(repoRoot, 'data', 'tomography', 'tilt_series', 'haadf_tilt_series_aligned.mrc');
otherFNs = {};
fprintf('111 \n');
projections = Dataset.load(filename);
p1 = projections.getProjection(1);
[min(p1(:)) max(p1(:))]
fprintf('222 \n');
%tilt_dimensions = (1:1:180);
%tilt_dimensions(end) = [];
%projections.setTiltAngles(tilt_dimensions,'deg');

%% Rotation of 90°, if necessary, 
% in image shown above, needles needs to be vertical

% rotate by 90° if necessary. The tilt axis needs to be approximately
% vertical in the projections, comment if no rotation is necessary
%projections = projections.rot90();
%%
%projections = projections.removeBGEachProjection(50);


%% Manipulate projections for alignment:
% Some black margins should be left around the object to allow center of
% mass calculations and to have the full object in the reconstruction

reducedProjections = duplicate(projections);
fprintf('333 \n');

% cut black margins on both sides, if necessary
%reducedProjections = reducedProjections.cutSides(300);
%reducedProjections = reducedProjections.cutSides(200);
%reducedProjections = reducedProjections.cutSides(100);

% remove slices on top and bottom if necessary
reducedProjections = reducedProjections.reduceSlices(00, 00);
fprintf('444 \n');
% Rebinning to reduce calculation time
rebin = 1;
reducedProjections = reducedProjections.rebin(rebin);
fprintf('555 \n');
% set black to 0
%reducedProjections = reducedProjections.subtractMin();

% add black margins on both sides if margins are to small
%reducedProjections = reducedProjections.addZeros(0);

%% %%%%%%%%%%%%%%%%%%%%%%%%%%% Alignment Procedure setup %%%%%%%%%%%%%%%%
%Initialize Alignment Sequence
totalAliSeq = AlignmentSequence();

%
CCAli = CrossCorrelationShiftCalculator();
CCAli.showImg = true;
bpFilter = BandPassFilt(0.05,0.3,5);
%bpFilter = BandPassFilt(0.001,0.01,5);%something huge?
bpFilter = BandPassFilt(0.01,0.2,5); %ET
%bpFilter = BandPassFilt(0.1,0.2,5);
%bpFilter = BandPassFilt(0.01,0.05,5);
%bpFilter = BandPassFilt(0.01,0.1,5); %nanoCT
%bpFilter = BandPassFilt(0.00001,0.05,5); %Bandpass filter, low cut: 0.05, high cut: 0.3, order: 5
%bpFilter = HighPassFilt(0.15,10); %Bandpass filter, low cut: 0.05, high cut: 0.3, order: 5
%bpFilter = BandPassEllipseFilt(0.05,0.2,0.3,0.2,5); %Anisotropic Bandpass filter, low cut: 0.05, high cut: 0.3, order: 5
sobelFilter = SobelFilt('y');
%sobelFilter.direction = 'y';
hanning = HanningWindow();
cutImg = CutImage(0,0); %(top,bottom) %%%%%%%%%%%%%%%%% Kichigin: not here.
%cutImg = CutImage(50); %(top,bottom)
cutImg.direction = 'y';
CCAli.addFilter(bpFilter);
CCAli.addFilter(hanning);
CCAli.addFilter(cutImg);
%CCAli.addFilter(sobelFilter);
CCAli.usFac = 100; %upsampling factor for subpixel accuracy

testProj = [6 10];
testProj = [1 5];
CCAli.test1D(reducedProjections, testProj)


% %%
% CCAli2 = CrossCorrelationShiftCalculator();
% CCAli2.showImg = true;
% bpFilter = BandPassFilt(0.04,0.2,5); %Bandpass filter, low cut: 0.05, high cut: 0.3, order: 5
% %bpFilter = HighPassFilt(0.15,10); %Bandpass filter, low cut: 0.05, high cut: 0.3, order: 5
% %bpFilter = BandPassEllipseFilt(0.05,0.2,0.3,0.2,5); %Anisotropic Bandpass filter, low cut: 0.05, high cut: 0.3, order: 5
% sobelFilter = SobelFilt('y');
% %sobelFilter.direction = 'y';
% hanning = HanningWindow();
% cutImg = CutImage(300);
% cutImg.direction = 'y';
% CCAli2.addFilter(bpFilter);
% %CCAli.addFilter(sobelFilter);
% CCAli2.addFilter(cutImg);
% %CCAli2.addFilter(hanning);
% CCAli2.usFac = 100; %upsampling factor for subpixel accuracy

% testProj = [6 7];
% CCAli2.test1D(reducedProjections, testProj)

%%
% Set up serial alignment by cross correlation and add to sequence
%initAlignment = RefProjAlignmentYshift(CCAli2,0);

%% set up center of mass for tilt axis

% set up center of mass alignment
threshold = 0; % pixels below threshold are set to zero
skip = 0; % cut projections on top and bottom by skip %%%%%%%%%%%%%%%%% Kichigin: not here.
%badProj = [1:2 14 40:41 85:87 131];
tiltAli = TiltAxisAligmentCenterOfMass(threshold, skip);
tiltAli.showImg = true;
%tiltAli.badProjections = badProj;

%add to sequence
%totalAliSeq.addAlignmentMethod(tiltAli,reducedProjections);
%totalAliSeq.addAlignmentMethod(initAlignment,reducedProjections);

%%
% set up N1 iterations of Projections matching using only aligned projections
% for y-shift, center of mass for x-shift and center of mass for tilt axis
% alignment

N1 = 3;
%N1 = 1;

% set up projection matching alignment
%reconstructionAlgo = SIRTAlgoAstraGPU(10); % set up which algorithm to use for projection matching
%method = 'alignedProjections'; % use only aligned projections
%method = 'withoutCurrentProjection';
%method = 'allProjections';
FA = CommonLineAlignment(CCAli);
FA.method = 'singleRef';

PMA1 = CommonLineAlignment(CCAli);
PMA1.method = 'alignedRef';
%PMA1.sumIt = true;
%PMA1.cut = 20;
%PMA1.method = method;
%PMA1 = RefProjAlignmentYshift(CCAli2,0);
%PMA1.badProjections = badProj;
%PMA1.randomOrder = true;
    
% set up column shift by center of mass
threshold = 0; % pixels below threshold are set to zero
%skip = [200 100]; % cut projections on top and bottom by skip
skip = [0 0];  % cut projections on top and bottom by skip %%%%%%%%%%%%%%%%% Kichigin: here.
CSA = ColumnShiftAligmentCenterOfMass(threshold, skip);
CSA.showImg = true;

%create sequence with projection matching, shift and tilt axis alignment
%and add N1 iterations to total alignment sequence
firstPMAiterations = AlignmentSequence();
firstPMAiterations.addAlignmentMethod(PMA1,reducedProjections);
firstPMAiterations.addAlignmentMethod(CSA,reducedProjections);
%firstPMAiterations.addAlignmentMethod(tiltAli,reducedProjections); %tilt-axis
%%
totalAliSeq.addAlignmentMethod(CSA,reducedProjections);
totalAliSeq.addAlignmentMethod(FA,reducedProjections);
%totalAliSeq.addAlignmentMethod(tiltAli,reducedProjections); %tilt-axis
%totalAliSeq.addAlignmentMethod(FA,reducedProjections);
totalAliSeq.addAlignmentSequence(firstPMAiterations, N1);
%totalAliSeq.addAlignmentMethod(CSA,reducedProjections);



%%  %%%%%%%%%%%% Run the alignment sequence to get alignment parameters
totalAliData = totalAliSeq.calculateAlignment();

reducedProjections = reducedProjections.applyAlignment(totalAliData);

%%

%% Apply to original sinograms and save alignment data
% multiply with rebin factor before application to full dataset
orgProjections = duplicate(projections);
totalAliData = multiply(totalAliData,rebin);
outputFilename = [filename(1:end-4),'_merged.h5'];
%projections.save(outputFilename);
%projections.save([outputFilename(1:end-3),'.mrc']);   

%projections = subtractMin(projections);
projections = projections.applyAlignment(totalAliData);
totalAliData.save([filename(1:end-4),'_shifts.mat']);
%outputFilename = [filename(1:end-2),'_aligned.h5'];
%projections.save(outputFilename);
projections.save([filename(1:end-4),'_toreal.mrc']);
%mrcWriter = MRCWriter();
%mrcWriter.writeFile(projections, outputFilename);
%%
% if cs == 3
% for ii = 1:size(otherFNs1,2)
%     cfn1 = otherFNs1{ii};
%     cfn2 = otherFNs2{ii};
%     projections1 = Dataset.load(cfn1);
%     projections2 = Dataset.load(cfn2);
%     projections2.setTiltAngles((-5:1:20)+84,'deg');
%     projections = merge(projections1,projections2);
%     projections = projections.removeBGEachProjection(50);
%     outputFilename = [cfn1(1:end-3),'.h5'];
%     projections.save(outputFilename);
%     projections.save([outputFilename(1:end-6),'.mrc']);   
%     outputFilename = [cfn1(1:end-6),'_aligned.h5'];
%     projections = projections.applyAlignment(totalAliData);
%     projections.save(outputFilename);
%     projections.save([outputFilename(1:end-3),'.mrc']);
% end
% else
% for ii = 1:size(otherFNs,2)
%     cfn = otherFNs{ii};
%     projections = Dataset.load(cfn);
%     projections = projections.removeBGEachProjection(50);
%     outputFilename = [cfn(1:end-3),'_aligned.h5'];
%     projections = projections.applyAlignment(totalAliData);
%     projections.save(outputFilename);
%     projections.save([outputFilename(1:end-1),'.mrc']);
% end
%end









