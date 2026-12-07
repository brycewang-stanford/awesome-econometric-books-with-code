#!/usr/bin/env python
# coding: utf-8

# In[13]:
import requests
from bs4 import BeautifulSoup
import pandas as pd

# URL of the webpage to scrape
url = 'https://www.klimadiagramme.de/Europa/special01.htm'

# Send a GET request to the webpage
response = requests.get(url)

# Check if the request was successful
if response.status_code == 200:
    # Parse the HTML content using BeautifulSoup
    soup = BeautifulSoup(response.content, "html.parser")

    # Find the table containing the 30-year averages
    table = soup.find('td', string='30-jähr. Mittel:').find_parent('table')

    # Initialize a list to store the data
    data = []

    # Extract the header row
    header_row = table.find('tr', bgcolor='ffe5e5')
    headers = [header.get_text() for header in header_row.find_all('td')]

    # Mapping of German terms to English terms
    month_translation = {
        'Jan': 'January',
        'Feb': 'February',
        'Mrz': 'March',
        'Apr': 'April',
        'Mai': 'May',
        'Jun': 'June',
        'Jul': 'July',
        'Aug': 'August',
        'Sep': 'September',
        'Okt': 'October',
        'Nov': 'November',
        'Dez': 'December',
        'Jahr': 'Year'
    }

    # Create new headers with English names
    english_headers = ['Thirty_Year_Period'] + [month_translation.get(header, header) for header in headers[1:]]

    # Iterate over the rows in the table to extract the data
    for row in table.find_all('tr')[1:19]:  # Skip the header row and limit to rows 1 to 18 (30-year averages)
        columns = row.find_all('td')
        year = columns[0].get_text().replace("[°C]", "").strip() # get rid of Celsius sign for unicode
        row_data = [year] + [col.get_text() for col in columns[1:]]
        data.append(row_data)

    # Convert the data into a pandas DataFrame
    df = pd.DataFrame(data, columns=english_headers)
    # Set the first column as the index
    df = df.set_index(english_headers[0])

    # Display the DataFrame
    print(df)

else:
    print("Failed to retrieve the webpage")


dta_file_path = "30_year_averages.dta"
df.to_stata(dta_file_path)





