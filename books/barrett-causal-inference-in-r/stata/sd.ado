*! sd.ado -- the book's seven_dwarfs_9 (or another hour): sd [hour]
* Ticket season as two 0/1 variables, regular and value (peak is the base,
* as in R); sorted by date as the Python helper does.
program define sd
    args hour
    circsv seven_dwarfs_train_2018
    if "`hour'" != "all" {
        if "`hour'" == "" local hour 9
        keep if wait_hour == `hour'
    }
    sort park_date wait_hour
    gen double regular = park_ticket_season == "regular"
    gen double value = park_ticket_season == "value"
end
