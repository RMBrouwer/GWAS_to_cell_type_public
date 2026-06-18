#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 17 09:49:17 2025
@author: Tanya Phung, adapted by Rachel Brouwer to scrape the title of the project and output name 
"""

import urllib.parse
import requests
import json
import argparse
import time
from selenium.webdriver import Chrome
from selenium.webdriver.common.by import By



parser = argparse.ArgumentParser()
parser.add_argument('-i', '--project_id', required=True, help="Example: e255b1c6-1143-4fa6-83a8-528f15b41038")
args = parser.parse_args()

project_id = args.project_id

# get output file name
driver = Chrome()
driver.get('https://explore.data.humancellatlas.org/projects/' + project_id + '/project-metadata')
time.sleep(8)
title = title = driver.find_elements(By.CLASS_NAME,"MuiTypography-root")[4].text
out_name = driver.find_elements(By.CLASS_NAME,"MuiTableCell-body")[1].text
driver.close()

if out_name != '':

    
    query_params = {
        'catalog': 'dcp47', #note here that this catalog number might change. It was dcp46 at some point and then updated to dcp47
        'size': 25,
        'filters': json.dumps({"projectId": {"is": [project_id]},
                               "contentDescription": {"is": ["Database entry metadata"]}})
    }
    query_string = urllib.parse.urlencode(query_params)

    url = "https://service.azul.data.humancellatlas.org/index/files?"+query_string
    content = requests.get(url)
    
    
    if content.status_code == 400:
         query_params = {
             'catalog': 'dcp46', #note here that this catalog number might change. It was dcp46 at some point and then updated to dcp47
             'size': 25,
             'filters': json.dumps({"projectId": {"is": [project_id]},
                                    "contentDescription": {"is": ["Database entry metadata"]}})
         }
         query_string = urllib.parse.urlencode(query_params)
    
         url = "https://service.azul.data.humancellatlas.org/index/files?"+query_string
         content = requests.get(url)
         
    content_json = json.loads(content.content)
    
    files_content = content_json["hits"][0]["files"]
    uuid = files_content[0]["uuid"]
    version = files_content[0]["version"]
    
    url_2 = requests.get("https://service.azul.data.humancellatlas.org/fetch/repository/files/" + uuid + "?catalog=dcp47&version=" + version)
    content_2_json = json.loads(url_2.content)
    
    url_3 = content_2_json["Location"]
    r = requests.get(url_3, allow_redirects=True)
    open('metadata_files/' + out_name, 'wb').write(r.content)
    
    print(title + " ; " + out_name + " ; " +  project_id)

else: 
    print(title + " ; " + 'no meta data available' + " ; " +  project_id)
