version 19.5
clear

* 1) Use python to download data into a csv.file
python:

# Load Modules
import requests
from bs4 import BeautifulSoup
import pandas as pd

# URL of the webpage to scrape
url = 'https://www.klimadiagramme.de/Europa/Karlsruhe/special01_web.htm'

# Send a GET request to the webpage
response = requests.get(url)

# Check if the request was successful
if response.status_code == 200:

    # Parse the HTML content using BeautifulSoup
    soup = BeautifulSoup(response.content, "html.parser")

    # Find the table containing the yearly data
    table = soup.find('td', string='Jahr').find_parent('table')

    # Initialize a list to store the data
    data = []

    # Iterate over the rows in the table to extract the data
    for row in table.find_all('tr')[1:254]:  # Skip the header row and limit to rows 1 to 254
        columns = row.find_all('td')
        year = columns[0].get_text().replace("[°C]", "").strip() # get rid of Celsius sign for unicode
        row_data = [year] + [col.get_text() for col in columns[1:]]
        data.append(row_data)

    # Convert the data into a pandas DataFrame
    df = pd.DataFrame(data)

else:
    print("Failed to retrieve the webpage")

# Write to CSV
selected_data = df.iloc[0:, 0:14,]
selected_data.to_csv('x.csv',index=False,header=False,na_rep='.')

end

* Clean with Stata 
import delimited year jan feb mar apr may jun jul aug sep oct nov dec mean   ///
  using x.csv, bindquotes(nobind) clear
destring _all, ignore("-") force replace float

local i 1
label variable year "Year"
foreach var of varlist jan-dec {
  label variable `var' "`:word `i++' of `c(Months)''"
}

label variable mean "Yearly average"

summarize year, meanonly
label data  "Mean temp. Karlsruhe `=r(min)'-`=r(max)'"
notes: "Source: https://www.klimadiagramme.de/Europa/Karlsruhe/special01_web.htm"

* Save it
save ka_temp, replace

erase x.csv

exit



