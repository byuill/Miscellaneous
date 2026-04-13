% Build Floodplain Subsurface Cross-Section Architecture Model
% 9/29/2011 Draft, Brendan Yuill
% 
% 9=wall; 1=clay; 2=sand; 0=openspace
% 


%% SET PRIMARY BOUNDARY CONDITIONS

%grid size = 
    gridDepth=300; 
    gridWidth=450;

    nodeDepth=.1; %m
    nodeWidth=10; %m

%channel size = 
    channelDepth=2; %m
    channelWidth=50; %m

    MeanderBendWidth=80;
    
    longitudinalSlope=.001;
    
    channelstartLocation=225; %in gridwidth/leftchannel bank
    
%time span = 
    timeFinish=1000; %10 yrs


% computed & simplified boundary conditions

    cD = round(channelDepth/nodeDepth);
    cW = round(channelWidth/nodeWidth);

    sw = gridWidth;
    sz = gridDepth;
    smb = MeanderBendWidth;

    t=1;
    tf=timeFinish;

%% INITIALIZE COUNTERS

    topReached=0; %times channel reach top of floodplain - more or less

    iAV=0;
    iLT=0;
    icumLT=0;
    iRT=0;
    icumRT=0;
    iFD=0;
    iEvent=0;
    iList=0;
    lastSubT = 0;
    
    
    %% TEST Counters
    
    probAvul = 0;
    FlTri = 1;
    iLogi = 0;
    iLogi = 1;
    AvulCounter = 1;
    MeanderCounter = 1;
    HydroCounter = 1;
    TrigCounter = 1;

%% MAKE GRID______________________________________

    %call 'MAKE' script
    MAKE

%                 "START MODEL PROCEEDURE"

while t < tf 
    
 %% CONTROL SUBSIDENCE
    
        currentT = t;
        subTrigger = currentT - lastSubT;
        if subTrigger > 100
            subsidence
            lastSubT = t;
        end
    
    
%                "Start Meander Sequence"
   
%% INITIATE A MEANDER SEQUENCE
   
% which way to meander?

if w < 5 %move away from walls
    dir = 1;
    
elseif wRB  > sw - 5
    dir = 2;
    
else     %random direction if in the middle of floodplain
   dir=randi([1,2]);
end
   
   switch dir
       case 1
           
            MeanLoc(MeanderCounter,1) = w;
            MeanLoc(MeanderCounter,2) = z;
            MeanderCounter =  MeanderCounter +1;
           
           iLog(iLogi,1) = 1;
           iLog(iLogi,2) = t;
           iLog(iLogi,3) = w;
           iLog(iLogi,4) = z;
           
           Meander_RT
           
           iRT=iRT+1;
           %column 5 is Sequence Termination
           iLog(iLogi,6) = t;
           iLog(iLogi,7) = w;
           iLog(iLogi,8) = z;
           iLog(iLogi,9) = i+cW;
           iLog(iLogi, 10) = Aggi;
           
           
           iLogi = iLogi + 1;
           
           
           
       case 2
           
            MeanLoc(MeanderCounter,1) = w;
            MeanLoc(MeanderCounter,2) = z;
            MeanderCounter =  MeanderCounter +1;
           
           iLog(iLogi,1) = 2;
           iLog(iLogi,2) = t;
           iLog(iLogi,3) = w;
           iLog(iLogi,4) = z;
           
           Meander_LT
           
           iLT=iLT+1;
           %column 5 is Sequence Termination
           iLog(iLogi,6) = t;
           iLog(iLogi,7) = w;
           iLog(iLogi,8) = z;
           iLog(iLogi,9) = i+cW;
           iLog(iLogi, 10) = Aggi;
           
           iLogi = iLogi + 1;
   end
   
   
   
   
end % end t<tf

%% MODEL OUTPUT

disp 'Meander Dir, t at Start, w at start, z at start, means of Term., t at end, w at end, z at end, i value, net agg.' 
iLog
disp '1 Neck Cutoff'
disp '2 Chute Cutoff'
disp '3 Process Avulsion'
disp '4 Probability Avulsion'
disp '5 Forced Avulsion'



       
  %PlotSubArc   %%%call the Plotting script     
      
       

    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
%     event=randi([1 (10-1+avulsProb)]);
%     
%     if event >=8          %%%current method used to select an event to occur
%         AV
%         iAV=iAV+1;        %%%Keep track of how many times event occured during simulation run
%         iEvent=iEvent+1;  %%%Keep track of order in which events occured
%         y(z,w)=iEvent;    %%%Keep track of location an event occured in grid y
%         iList=iList+1;
%         List(iList,1)=1;  %%%Mark a '1' in iList for every Avulsion that occured
%         List(iList,2)=z;
%         List(iList,3)=w;
%         t=t+2;             %%%Current method used to designate a time period for each event
%     elseif event >=6
%         LT
%         iLT=iLT+1;
%         iEvent=iEvent+1;
%         y(z,w)=iEvent;
%         icumLT=icumLT+i;
%         iList=iList+1;
%         List(iList,1)=2;
%         List(iList,2)=z;
%         List(iList,3)=w;
%         List(iList,4)=starti-i;
%         t=t+i;
%     elseif event >=4
%         RT
%         iRT=iRT+1;
%         iEvent=iEvent+1;
%         y(z,w)=iEvent;
%         icumRT=icumRT+i;
%         iList=iList+1;
%         List(iList,1)=3;
%         List(iList,2)=z;
%         List(iList,3)=w;
%         List(iList,4)=starti+i;
%         t=t+i;
%     else
%         FD                  %%%Metrics for FD are computed within the FD code
%         
%     end
% end
% 
% 
% %%%Fill in any voidspace at th econclusion of the simulation (there should
% %%%not be much!)
% for counterZ=z:sz
%     for counterW=1:sw
%     if x(counterZ,counterW)==0 && x(counterZ-1,counterW)~=0
%         x(counterZ,counterW)=1;
%     end
%     end
% end
% 
% %%%OUTPUT
% %x
% avulsions=iAV
% meandersLeft=iLT
% cumulativeLefT=icumLT
% meandersRight=iRT
% cumulativeRight=icumRT
% floods=iFD
% 
% PlotSubArc   %%%call the Plotting script






        
    
    
















