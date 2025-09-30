 
 
clear all;
close all;
D=2;
delete('lifetime1_liquid_new.txt');
delete('numcells.txt');


 
rng('shuffle');

dt=10;
nSteps =15000;  %default 10000; 20000
k=0.1;
R_wall=50;

Polar=zeros(nSteps,1);

scat_fun=zeros(nSteps,1);  
 
cyclenum =1;
 
ds_msd=zeros(nSteps,100); 
 
radG=zeros(nSteps,cyclenum); 
 
den=zeros(nSteps,cyclenum);
 
df=zeros(nSteps,cyclenum);
 
ds_msdav=zeros(nSteps,1); 
mean_pressure=zeros(nSteps,1);
fraction_cells=zeros(nSteps,1);
 
radG_av=zeros(nSteps,1);
no_cells=zeros(nSteps,1);
 
den_av=zeros(nSteps,1);
bond_configuration=zeros(nSteps,1);
packing_fraction=zeros(nSteps,1);
 
df_av=zeros(nSteps,1);
countnumini=zeros(cyclenum,1);

 

displhis=zeros(nSteps+1,1);
displhis1=zeros(nSteps+1,1);
displhis2=zeros(nSteps+1,1);
deathcons=100;

liferows=1;
visdata=zeros(liferows,19);
visdata_row=zeros(liferows,19);

initial_radius=15;

for cyclemsd=1:cyclenum
    
   numin=20;
    
    
    % ===================
    %     Initialize
    % ===================
    
    % Set configuration parameters
    nPart = numin;        % Number of particles
     density = 0.001;     % Density of particles
    mass = 1;           % Particles' mass
    nDim = 2;           % The dimensionality of the system (3D in our case)
    
    % Set simulation parameters
   
    printFreq = 1000;     % Printing frequency
    
    plotFreq = 100;  %plot frequency
    %volrate = 1.4; %rate of vol growth dv/dt
    radmitosis = 3.7; %mitotic radius aka critical size previously 5.0
    samplecounter = 1;
    %min_rad=1.6;
    eta=0.005; %ECM Viscosity
    gfac=0.05;
    taumin = gfac*50000; % second - minimum cell cycle time
    neighbors=zeros(0,1);
    p_c=0.00001;
    dt = 10;         % Integration time
    dt2 = dt*dt;        % Integration time, squared
    break_index=0;
    
    track(nDim,nSteps+1,numin)=zeros;
    pressure_history(1,nSteps,numin)=zeros;
    force_history(nDim,nSteps,numin)=zeros;
    coordination_history(1,nSteps,numin)=zeros;

    
    % Set initial configuration
    [coords] = initCubicGrid_2d(nPart,initial_radius);
  
    
    % Set initial velocities with random numbers
    vels = zeros(nDim,nPart);
    
    
    %randomly assign a radius to each particle
    rad = zeros(nPart,1);
    modulus = zeros(nPart,1);
    poisson = zeros(nPart,1);
    receptor = zeros(nPart,1);
    ligand = zeros(nPart,1);
    label= zeros(nPart,1);
    timer=zeros(nPart,1);

    
    
    for part = 1:nPart
        rad(part,1) = randgaussrad(5,0.001);  %all start at the same size
        %rad(part,1)=4.5;
        modulus(part,1) = randgaussrad(10^-3,10^-4);
        poisson(part,1) = randgaussrad(0.5,0.02);
        receptor(part,1) = randgaussrad(1.0,0.02);
        ligand(part,1) = randgaussrad(1.0,0.02);
        birth_time(part,1)=0;
        life_time(part,1)=0;
        label(part,1)=part;
        timer(part,1)=1;
    end
    
    
    
    
    % ===================
    % Molecular Dynamics
    % ===================
    
  %  position = zeros(nSteps,nPart);      {We don't need it.}
    
    time = 0; % Following simulation time
    
    volrate = (pi*(radmitosis)^2)/(2*taumin);
    for avini=1:numin
        initial(:,avini)=coords(:,avini);
    end
    
    for avini=1:numin
    track(:,1,avini)=coords(:,avini);
    end
%     track2(:,1)=coords(:,2);
%     track3(:,1)=coords(:,3);
     no_of_cells_ever_involved =  nPart;  

    
     bound_rad=initial_radius;

     connector_list=0;

     vels_mag_dist=[];
     pressure_dist=[];

    for step = 1:nSteps
        
        centerM = zeros(nDim,1);
        
 %       nPart = size(rad,1);
        
        % === Calculate new forces ===
        [forces,gamma3,pressure,coordination_number,mean_vel] = LJ_Force_2d(coords,rad,poisson,modulus,nPart,receptor,ligand,vels);

        %force_curvature_energy= extractdata(force_curvature_energy_dl);

        [forcew] = repulsive_force(coords,R_wall,rad,k,nPart);

       
        
     

        %    countdr=0;
         if mod(step,100) == 0
                        % countdr = countdr+1;
                         %deltart(countdr,cyclemsd) = rtumor(coords,centerM);
 
             for part=1:nPart
                visdata(1,1:2)=coords(1:2,part);
                visdata(1,3)= label(part,1);
                visdata(1,4)= life_time(part,1);
                visdata(1,5)= step*dt;
                visdata(1,6)= receptor(part,1);
                visdata(1,7)= ligand(part,1);
                visdata(1,9)= poisson(part,1);
                visdata(1,10)= rad(part,1);
                visdata(1,11:12)=vels(1:2,part);
                visdata(1,13)=pressure(part,1);
                visdata(1,14:15)=forces(:,part);
                visdata(1,16)=modulus(part,1);
                visdata(1,17:18)=forcew(:,part);
                visdata(1,19)=timer(part,1);
                %visdata(1,16:17)=linked_information(part,:);
                visdata_row= visdata(1,:);
                save('lifetime1_liquid_new.txt','visdata_row', '-ascii','-append');
             end
          end


     
        
        mean_pressure(step,1)=mean(pressure);
        
        coords_old=coords;

        %bound_rad=bound_rad+rate_of_increase*dt;

        

        for part =1:nPart
       
         
            gammat = 6*pi*eta*rad(part,1);
            
            
           coords(:,part) = coords(:,part)+(dt*(forces(:,part)+forcew(:,part)))/(gammat);
           
                      
            % Update velocities - All velocities are updated at once
            vels(:,part) = (coords(:,part)-coords_old(:,part))/dt;
            vels_mag_dist(end+1,1)=norm(vels(:,part));
            pressure_dist(end+1,1)=pressure(part,1);
            life_time(part,1)=life_time(part,1)+dt;
            
        end       
         
        % === First integration step ===
        
        %update the size of particles - all radii updated at one time
        death = 0.0;    %since death probability is zero, there will be no death events.
     
        deadpart=0;
         deadparti=0;
        deadindex= zeros;  
         deadindexi = zeros;
         
        for part=1:nPart
            
            if rand < death*dt
                
                deadpart=deadpart+1;
                deadindex(deadpart,1) = part;
                
            elseif (mod(timer(part,1),taumin) ~= 0) && (pressure(part,1) < p_c)

                %grate = (volrate/(2*pi*rad(part,1)));

		        timer(part,1) = timer(part,1) + 1;
             
                
            elseif (mod(timer(part,1),taumin) == 0) && (pressure(part,1) < p_c)
    
                rad(end+1,1)=(2^(-1/2))*rad(part,1);
                %rad(nPart,1) = (2^(-1/3))*rad(part,1); %new radius after division
                rad(part,1) = (2^(-1/2))*rad(part,1); 
                modulus(end+1,1) = randgaussrad(10^-3,10^-4);
                poisson(end+1,1) = randgaussrad(0.5,0.02);
                receptor(end+1,1) = randgaussrad(1.0,0.02);
                ligand(end+1,1) = randgaussrad(1.0,0.02);
                birth_time(end+1,1)=step;
                life_time(end+1,1)=0;
                timer(part,1) = timer(part,1) + 1;
                timer(end+1,1)=1;
                
                no_of_cells_ever_involved= no_of_cells_ever_involved +1;
                label(end+1,1)= no_of_cells_ever_involved; 
                
                
                
              
                vels(:,end+1)= ([0,0]');
                
                pressure(end+1,1)=pressure(part,1);
                
                
             
                a=0;
                b=1;
            
                r5=2*pi*(b-a).*rand(1) + 2*pi*a;
                psi=size(coords,2)+1;
                
                coords(1,psi) = coords(1,part)+radmitosis*(1-2^(-1/2))*cos(r5);
                
                
                coords(2,psi) = coords(2,part)+radmitosis*(1-2^(-1/2))*sin(r5);
                
               
                coords(1,part)=coords(1,part)-radmitosis*(1-2^(-1/2))*cos(r5);
                
                coords(2,part)=coords(2,part)-radmitosis*(1-2^(-1/2))*sin(r5);

	           
                
            end
            
            
            % center of mass
            
        end


        % if deadpart > 0 
        % 
        %         coords(:,deadindex(1:deadpart))=[];
        %         rad(deadindex(1:deadpart))=[];
        %         modulus(deadindex(1:deadpart)) = [];
        %         poisson(deadindex(1:deadpart)) = [];
        %         receptor(deadindex(1:deadpart)) =[];
        %         ligand(deadindex(1:deadpart)) = [];
        %         vels(:,deadindex(1:deadpart))= [];
		%         %lifetime(deadindex(1:deadpart),:)=[];
        %         label(deadindex(1:deadpart))= [];        
        % 
	    %     % for part=1:deadpart
        %     % 
		%     %          if deadindex(part,1)<= numin
        %     %             deadnumin=deadnumin+1;
        %     %             deadindexn(deadnumin,1)=deadindex(part,1);
        %     %          end
        %     % 
        %     % end
        % 
        % end
   

        numin=size(initial,2);
        
        nPart=size(coords,2);
        no_cells(step,1)=nPart;
       
        for part=1:nPart
            centerM(1,1) = centerM(1,1) + coords(1,part)/nPart;
            centerM(2,1) = centerM(2,1) + coords(2,part)/nPart;
           
        end
        for part=1:nPart
            radG(step,cyclemsd) = radG(step,cyclemsd) + ...
                ((norm(coords(:,part) - centerM(:,1)))^2)/nPart;  
        end
        
        den(step,cyclemsd) =nPart/(pi*radG(step,cyclemsd));  
        packing_fraction(step,1)=nPart*pi*(mean(rad))^2/(pi*radG(step,cyclemsd));
        
        radG_av(step) = radG_av(step) + (radG(step,cyclemsd)/cyclenum);
        
        den_av(step) = den_av(step) + (den(step,cyclemsd)/cyclenum);
        
        % === Move time forward ===
        time = time + dt;
        
        if mod(step,printFreq) == 0
            nPart 
            step
            
        end
        
     
        
 
                
        save('numcells.txt','nPart','-ascii','-append');	 

         
    end
    
    
    
    displx=0;
    %countervh=0;
    histindex=0;
    histindex1=0;
    histindex2=0;
    
    
    
    
    
    
    radG_inst(1,1) = sqrt(radG(step,cyclemsd));
    rho = nPart/(pi*radG_inst^2);
    
    L=2*radG_inst(1,1);
    dL = 1.0;
    
    
    nindex = 0;
    countA = 0;
    
   
    
    countnumini(cyclemsd,1) = numin;


    
end

   
   
