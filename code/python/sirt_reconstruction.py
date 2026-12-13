# -*- coding: utf-8 -*-
"""
Created on Wed Dec 30 10:27:48 2020

@author: Silvan Englisch

"""
#SIRT_5
import englisch_toolbox as etb
import numpy as np
import os
import csv


if __name__ == "__main__": 
    multirecon=True
    multiproperties=[]
    while multirecon==True:
        ninput,selected_values=etb.selection()
        select=selected_values[ninput[0]]
        try:
            usedSlices=int(select[3]) 
        except:usedSlices=[]
        value_dict={
                'cosmic radiation correction':[],
                'invert':[],
                'reference correction':[],
                'aligned':[],
                'exclude last image':'n',
                'rotate':0,
                'min_constraint':False,
                'centershift':0,
                'tilt':0,
                'sino_value':0,
                'reconsteps':100,
                'thickness':10,
                'FSC_input':'n',
                'FSC_values':np.array([512,512,512,600]),
                'lower projections':'n',
                'histogram adjustment':[],
                'imageNames':select[1],
                'imageFolder':select[2].replace("\\" ,"/")+str('/'),
                'properties':select[2].replace("\\" ,"/")+str('/')+str('Properties'),
                'parts':4,
                'y':1024,
                'x':1024,
                'usedSlices': usedSlices,
                'mode_3D':'SIRT3D_CUDA',
                'mode_2D':'SIRT_CUDA',
                'missing_wedge':0,# Default should be 0
                'tilt_range':180,# Total angular range in degrees: 180 for normal/missing-wedge series, 360 for full-rotation series (set missing_wedge to 0 then)
                'res':64,
                'GPU':0,
                'ninput':ninput,
                'selected_values':selected_values,
                'fast':True,
                'window_size': 10,
                'sizelimit':120000000/32,
                'stitched':False,
                'line':512,
                'cupping': 'n'
                }
        if len(ninput)>1:
            print('stitching')
            
            tiltseries=etb.stitching(value_dict)
            value_dict['stitching']= True
        else:    
            tiltseries, meta= etb.tiltseries_import(value_dict)
            try:
                reference=meta['reference']
            except: reference=tiltseries[:,0,:]
        print('to do: number tilt, export pre reconstruction tilt series')

        if value_dict['line'] >= tiltseries.shape[0]:
            value_dict['line'] = tiltseries.shape[0] // 2

        y=tiltseries.shape[0]
        usedSlices=tiltseries.shape[1]
        x=tiltseries.shape[2]
        value_dict['x']=x
        value_dict['usedSlices']=usedSlices
        value_dict['y']=y
        
        data_dict={
                'reference': reference,
                'tiltseries':tiltseries,
                'mask':np.ones((y,x),dtype=np.float32),
                'recon_slice':np.ones((y,x),dtype=np.float32),
                'testimage':tiltseries[:,0,:],
                'testslice':tiltseries[:,:,0],
                }
        print('min: ' + str(np.min(tiltseries)))
        print()
        data_dict=etb.show_first_image(data_dict)
        if not os.path.exists(value_dict['properties']):
            os.mkdir(value_dict['properties'])
        value_dict['properties']=value_dict['properties']+str('/')
        if not input('advanced mode? y/n [default y] ')=='n':
            keepON=True
            value_dict['fast']=False
            while keepON==True:
                print('What to do?')
                print('1: cosmic radiation correction')
                print('2: invert')
                print('3: reference correction')
                print('4: align with SIFT/from txrm file/from csv file')
                print('5: exclude last image')
                print('6: rotate (ensure 1 and 2 are done before)')
                print('7: minimum constraint')
                print('8: centershift')
                print('9: tilt')
                print('10: norm (needed if only positive values, do centershift and tilt in advance)')
                print('11: iterations')
                print('12: mask')
                print('13: include FSC')
                print('14: lower projections')
                print('15: histogram adjustment')
                print('16: lineplots of last image')
                print('17: cupping correction')
                print('0: nothing')
                f_input=int(input('type number: '))
                if f_input==1:
                    print('cosmic radiation correction')
                    value_dict,data_dict=etb.cosmic_radiation_correction(value_dict,data_dict)
                if f_input==2:
                    print('invert')
                    value_dict,data_dict=etb.adjust_value_and_invert(value_dict,data_dict)
                if f_input==3:
                    print('reference correction')
                    value_dict,data_dict=etb.reference_correction(value_dict,data_dict)
                if f_input==4:
                    print('align with SIFT/from txrm file/from csv file')
                    value_dict,data_dict=etb.alignment(value_dict,data_dict,meta)
                if f_input==5:
                    print('exclude last image')
                    value_dict,data_dict=etb.delete_last_proj(value_dict,data_dict)
                if f_input==6:
                    print('rotate (ensure 1 and 3 are done before)')
                    value_dict,data_dict=etb.rotate(value_dict,data_dict)
                if f_input==7:
                    print('minimum constraint')
                    value_dict,data_dict=etb.select_minimum_constraint(value_dict,data_dict)
                if f_input==8:
                    print('centershift')
                    value_dict,data_dict=etb.centershift(value_dict,data_dict)
                if f_input==9:
                    print('tilt')
                    value_dict,data_dict=etb.tilt(value_dict,data_dict)
                if f_input==10:
                    print('norm (needed if only positive values)')
                    value_dict,data_dict=etb.make_norm(value_dict,data_dict)
                if f_input==11:
                    print('iterations')
                    value_dict,data_dict=etb.select_reconstruction_steps(value_dict,data_dict)
                if f_input==12:
                    print('mask')
                    value_dict,data_dict=etb.make_mask(value_dict,data_dict)
                if f_input==13:
                    print('include FSC')
                    value_dict,data_dict=etb.select_resolution_measurement(value_dict,data_dict)
                if f_input==14:
                    print('lower projections')
                    value_dict,data_dict=etb.lower_proj(value_dict,data_dict)
                if f_input==15:
                    print('histogram adjustment')
                    value_dict,data_dict=etb.histogram_adjustment(value_dict,data_dict)
                if f_input==16:
                    print('line plots of last image')
                    etb.lineplots_of_last_image(value_dict,data_dict)
                if f_input==17:
                    print('cupping correction')
                    value_dict,data_dict=etb.cupping_correction(value_dict,data_dict)
                if f_input==0:
                    print('0: nothing')
                if input('ready for reconstruction? y/n [default n] ')=='y':
                    keepON=False
        else:
            print('Fast way')
        value_dict,data_dict=etb.calculate_parts(value_dict,data_dict)
        properties=[value_dict,data_dict]
        multiproperties.append(properties)
        if not input('another one? y/n [default n]')=='y':
            multirecon=False
    for properties in multiproperties:
        value_dict=properties[0]
        data_dict=properties[1]
        if not value_dict['FSC_input']=='only':
            etb.main_recon(value_dict,data_dict)
        if value_dict['FSC_input']=='y' or value_dict['FSC_input']=='only':
            etb.main_recon_resolution(value_dict,data_dict)
        
        with open(str(value_dict['properties'])+str('properties.csv'), 'w') as csv_file:  
            writer = csv.writer(csv_file,delimiter= ';')
            for key, value in value_dict.items():
                if not key=='selected_values':
                    writer.writerow([key, value])
    print('Finished')